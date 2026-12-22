#!/usr/bin/env python3
"""Exercise the public M3 rollout with real legacy files. No synthetic v2 reader."""
import argparse
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tempfile


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def check_text_records(run, restart, resumed, saved):
    # Start has one Hubbard field per site and slice. The native seed may span several records.
    nfields = 6 * 6 * 50
    records = restart["confin_0"].splitlines()
    fields = records[-nfields:]
    words = b" ".join(records[:-nfields]).replace(b",", b" ").split()
    require(words and all(re.fullmatch(rb"[+-]?\d+", w) for w in words), "bad native fixture")
    seed = b" ".join(words)

    def inputs(row, values=fields):
        return {**restart, "confin_0": row + b"\n" + b"\n".join(values) + b"\n"}

    wrapped = run("wrapped", inputs=inputs(b"1*" + words[0] + b"\n" + b", ".join(words[1:])))
    require((wrapped / "confout_0").read_bytes() == (resumed / "confout_0").read_bytes(),
            "rewrapping native words changed continuation")
    run("leading-zero", inputs=inputs(b" ".join([b"0", *words[1:]])))

    # Omit seeds so a missed refusal cannot pass by failing later in model initialisation.
    for name, row in [
            ("slash", b"/"), ("leading-null", b"," + b" ".join(words[1:])),
            ("null", words[0] + b",, " + b" ".join(words[2:])),
            ("repeat-null", b"1* " + b" ".join(words[1:])),
            ("signed-repeat", b"+1*" + seed), ("extra-repeat", b"2*" + seed),
            ("extra", seed + b" 9123"), ("trailing-marker", seed + b" #ALF_RESTART 2"),
            ("overlong", seed + b" " * (256 + 32 * len(words)) + b" 1"),
            ("overflow", b"2147483648 " + b" ".join(words[1:]))]:
        run(name, inputs=inputs(row), refuse="invalid legacy seed", seeds=False)
    run("short-seed", inputs=inputs(b" ".join(words[:-1])), refuse="invalid legacy", seeds=False)
    if len(words) >= 2:
        # A zero-length record cannot supply another copy of the preceding word.
        missing = words[0] + b"\n\n" + b" ".join(words[2:])
        run("missing-word", inputs=inputs(missing), refuse="invalid legacy", seeds=False)
    run("short-fields", inputs=inputs(seed, fields[:-1]), refuse="invalid legacy field", seeds=False)
    run("missing-field", inputs=inputs(seed, [fields[0], b"", *fields[2:]]),
        refuse="invalid legacy field", seeds=False)
    for name, value in [("slash-field", b"/"), ("null-field", b","), ("extra-field", b"1 2")]:
        run(name, inputs=inputs(seed, [fields[0], value, *fields[2:]]), refuse="invalid legacy field", seeds=False)

    # The optional cache is the only permitted trailer. It must not hide another record.
    header = b"#restart_cache\n"
    marker = b"#ALF_RESTART 2\n"

    def trailer(value):
        return {**restart, "confin_0": restart["confin_0"] + value}

    for tag, suffix in [
            ("hidden", b" " * 256 + marker),
            ("header", header.rstrip().ljust(256) + marker + b"0\n"),
            ("count", header + b"0 " + marker),
            ("value", header + b"1\n.625 " + marker),
            ("null", header + b"1\n/\n"),
            ("duplicate", (header + b"1\n1\n") * 2),
            ("short", header + b"2\n1\n"),
            ("missing", header + b"2\n1\n\n"),
            ("extra", header + b"1\n.125 42\n")]:
        run("trailer-" + tag, inputs=trailer(suffix), seeds=False,
            refuse="damaged #restart_cache" if tag not in ("hidden", "header") else "invalid legacy trailer")

    spaced = inputs(b"\n" + b"\n\n".join(words), [fields[0], b"", *fields[1:]])
    for tag, fixture in [("records", spaced), ("blanks", trailer(b"\n  \n")),
                         ("empty", trailer(header + b"0\n")),
                         ("unused", trailer(header + b"2\n-.625D+00\nNaN\n")),
                         ("spaced", trailer(header + b"2\n1\n\n2\n"))]:
        result = run("trailer-" + tag, inputs=fixture)
        require(saved(result) == saved(resumed), f"trailer-{tag} changed legacy continuation")

    # Some list readers silently skip a semicolon or ignore part of a complex pair.
    for label, model, valid, damaged in [
            ("real", dict(Continuous=".true."), b"-.125D+00",
             [b";", b"1.25;#ALF_RESTART", b"+.", b"1-"]),
            ("pair", dict(ham_name='"Spin_Peierls"'), b"( +1.E0, .125-000 )",
             [b"(1,,2)", b"(1,1,2)", b"(1 2,1)", b"(1,.)"])]:
        fixture = saved(run(label, model=model))
        rows = fixture["confin_0"].splitlines()
        pos = len(rows) - nfields + 1 if label == "real" else next(i for i, row in enumerate(rows) if b"(" in row)
        for i, value in enumerate([valid, *damaged]):
            rows[pos] = value
            case = {**fixture, "confin_0": b"\n".join(rows) + b"\n"}
            run(f"{label}-{i}", model=model, inputs=case, seeds=i == 0,
                refuse="invalid legacy field" if i else None)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("start", type=Path)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--mpiexec", default="")
    parser.add_argument("--hdf5", action="store_true")
    parser.add_argument("--one-only", action="store_true")
    parser.add_argument("--ranks", type=int, default=1)
    args = parser.parse_args()
    command = [*shlex.split(args.mpiexec), str(args.exe.resolve())]
    template = (args.start / "parameters").read_text()
    suffix = ".h5" if args.hdf5 else ""
    kind = "hdf5" if args.hdf5 else "text"
    failures = []
    passed = []

    def run(name, request=None, *, extra="", inputs=None, count=1, refuse=None, seeds=True, model=None):
        folder = root / name
        folder.mkdir()
        parameters = template
        edits = dict(NSweep=1, NBin=1, Ltau=0, N_walkers=count)
        if request is not None or extra:
            edits["Accel_file"] = '"accel"'
            setting = "" if request is None else f'rng = "{request}"\n'
            (folder / "accel").write_text(f"&ACCEL\n{setting}{extra}/\n")
        edits.update(model or {})
        for field, value in edits.items():
            # The first ham_U belongs to Hubbard. Other models have their own namelists.
            parameters, n = re.subn(rf"(?im)^[ \t]*{field}[ \t]*=.*$", f"{field} = {value}", parameters,
                                    count=1 if field == "ham_U" else 0)
            require(n == 1, f"{field} escaped the fixture")
        (folder / "parameters").write_text(parameters)
        if seeds:
            shutil.copyfile(args.start / "seeds", folder / "seeds")
        for file, data in (inputs or {}).items():
            (folder / file).write_bytes(data)
        # A refusal must happen before the model asks for a seed or a writer can replace old output.
        previous = folder / ("confout_0" + suffix)
        if refuse:
            previous.write_bytes(b"last valid checkpoint\n")
        # Collect each diagnostic locally. MPI_Abort may interrupt launcher forwarding.
        launch = command
        if refuse and args.mpiexec:
            launch = [*command[:-1], "sh", "-c", 'exec "$0" > "rank.$$" 2>&1', command[-1]]
        process = subprocess.run(launch, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 timeout=180, check=False)
        out = process.stdout.decode(errors="replace")
        out += "".join(p.read_text(errors="replace") for p in folder.glob("rank.*"))
        info = (folder / "info").read_text(errors="replace") if (folder / "info").is_file() else ""
        try:
            if refuse:
                require(process.returncode != 0 and refuse in out, f"expected refusal {refuse!r}")
                require("No initial configuration" not in info + out and "FIN TIME:" not in info, "advanced")
                require(not (folder / "data.h5").exists(), "opened output")
                require(previous.read_bytes() == b"last valid checkpoint\n", "overwrote prior checkpoint")
                require(list(folder.glob("confout_*")) == [previous], "wrote another checkpoint")
                require(all((folder / f).read_bytes() == data for f, data in (inputs or {}).items()), "changed input")
            else:
                require(process.returncode == 0 and "FIN TIME:" in info, "failed run")
                source = "file" if request is not None else "untuned default"
                value = request or "auto"
                require(len(re.findall(rf'(?m)^ rng + = "{value}" +\({source}\) *$', info)) == 1,
                        f"missing setting or source {value} {source}")
                selection = f" RNG requested={value} effective=fortran stream=1 state=1"
                require(info.splitlines().count(selection) == 1, "wrong generator or version")
                if inputs:
                    mode = f" RNG mode=continue input=legacy-{kind} reason=stored generator"
                else:
                    reason = "initial policy" if value == "auto" else "explicit request"
                    mode = f" RNG mode=fresh input=none reason={reason}"
                require(info.splitlines().count(mode) == 1, "wrong restart provenance")
                require(" RNG owner=parameter group and logical walker" in info and
                        "legacy files cannot verify runtime or remapped IDs" in info, "missing limits")
                require(all((folder / f"confout_{i}{suffix}").is_file() for i in range(count * args.ranks)),
                        "incomplete checkpoint")
            passed.append(name)
        except AssertionError as error:
            failures.append(f"{name} rc={process.returncode} {error}\n{out[-500:]}")
            if not refuse:
                # Surface the failed process before any comparison of its missing output.
                raise AssertionError("\n".join(failures)) from error
        return folder

    def saved(folder):
        return {p.name.replace("confout_", "confin_"): p.read_bytes() for p in folder.glob("confout_*")}

    with tempfile.TemporaryDirectory(prefix="rng-startup-", dir=".") as scratch:
        root = Path(scratch)
        reference = run("absent")
        auto = run("auto", "auto")
        explicit = run("explicit", "fortran")
        run("unknown", "fortran-extra", refuse="rng must be auto, fortran or philox", seeds=False)
        # Sequential MALA can now start a Philox run. A legacy checkpoint still fixes
        # the generator, even with experimental settings. Reject before touching output.
        refused = dict(refuse="conflicts with the saved RNG", inputs=saved(reference),
                       model=dict(Continuous=".true.", Sequential_MALA=".true."), seeds=False)
        run("disabled", "philox", **refused)
        run("experimental", "philox", extra="allow_experimental = .true.\n", **refused)
        run("twice", "auto", extra='rng = "fortran"\n', refuse="is set twice", seeds=False)
        for key in ("rng_format", "configuration_import"):
            run(key, extra=f"{key} = 1\n", refuse=f"unknown setting {key}", seeds=False)
        restart = saved(reference)
        require(restart, "missing legacy fixture")
        base = run("resume", inputs=restart)
        resumed = run("match", "fortran", inputs=restart)
        run("conflict", "philox", inputs=restart, refuse="conflicts with the saved RNG", seeds=False)
        if not args.hdf5:
            check_text_records(run, restart, base, saved)
        else:
            # A zero-field checkpoint contains the seed alone. Never drop a saved field array.
            free = dict(ham_U="0.d0")
            empty = saved(run("zero-fields", model=free))
            run("zero-continue", model=free, inputs=empty)
            run("zero-missing", inputs=empty, seeds=False, refuse="has no dataset 'configuration'")
            mismatch = "dataset 'configuration' does not fit the fields"
            run("zero-extra", model=free, inputs=restart, seeds=False, refuse=mismatch)
            if not args.one_only:
                mixed = {"confin_0.h5": empty["confin_0.h5"], "confin_1.h5": restart["confin_0.h5"]}
                run("zero-last", model=free, inputs=mixed, count=2 if args.ranks == 1 else 1,
                    seeds=False, refuse=mismatch)
        run("marker", inputs={f"confin_{i}": b"#ALF_RESTART 2\n" for i in range(args.ranks)}, refuse="invalid legacy seed", seeds=False)
        if not args.hdf5 and not failures:
            require(saved(reference) == saved(auto) == saved(explicit), "changed fresh native trajectory")
            require(saved(base) == saved(resumed), "changed continuation")
        # No missing file may silently turn a subset of a run into a new stream.
        if not args.one_only:
            count = 2 if args.ranks == 1 else 1
            first = "confin_0" + suffix
            last = "confin_1" + suffix
            run("missing-first", inputs={last: restart[first]}, count=count, refuse="incomplete restart inventory")
            run("missing-last", inputs={first: restart[first]}, count=count, refuse="incomplete restart inventory")
            run("mixed", inputs={first: restart[first], last: restart[first], "confin_1" + ("" if suffix else ".h5"): b"?"},
                count=count, refuse="incomplete restart inventory")
            run("damaged-last", inputs={first: restart[first], last: b"bad\n"}, count=count, seeds=False,
                refuse="cannot be opened as an HDF5 file" if suffix else "invalid legacy seed")
        if args.ranks == 2 and not args.one_only:
            # Give ranks different views without deriving any stream identity from placement.
            # Both directories are complete in isolation. Either rank can claim the first.
            for views in (["mode", "format"] if args.hdf5 else ["mode"]):
                work = root / views
                work.mkdir()
                for label in ("first", "second"):
                    folder = work / label
                    folder.mkdir()
                    text = re.sub(r"(?im)^[ \t]*N_walkers[ \t]*=.*$", "N_walkers = 2",
                                  (reference / "parameters").read_text())
                    (folder / "parameters").write_text(text)
                    shutil.copyfile(args.start / "seeds", folder / "seeds")
                    for i in range(4):
                        if label == "first":
                            (folder / f"confin_{i}{suffix}").write_bytes(restart["confin_0" + suffix])
                        elif views == "format":
                            # Format disagreement must precede payload access.
                            (folder / f"confin_{i}").write_bytes(b"unreadable\n")
                wrapper = ('if mkdir claimed 2>/dev/null; then cd first; else cd second; fi && '
                           'exec "$0" > rank.out 2>&1')
                cp = subprocess.run([*command[:-1], "sh", "-c", wrapper, command[-1]], cwd=work, timeout=180,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False)
                logs = list(work.glob("*/rank.out"))
                text = "".join(p.read_text(errors="replace") for p in logs)
                expected = ("confin_0 exists in some parameter-set folders" if views == "mode" else
                            "inconsistent restart formats within a parameter group")
                if len(logs) != 2 or not cp.returncode or expected not in text or any(work.glob("*/confout_*")):
                    failures.append(f"rank views {views} rc={cp.returncode} {text[-400:]}")
                else:
                    passed.append("rank-" + views)
    print("PASS", len(passed), "startup cases", *passed)
    if failures:
        raise AssertionError("\n".join(failures))


if __name__ == "__main__":
    main()
