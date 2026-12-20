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
    failures = []
    passed = []

    def run(name, *, inputs=None, count=1, refuse=None, seeds=True):
        folder = root / name
        folder.mkdir()
        parameters = template
        edits = dict(NSweep=1, NBin=1, Ltau=0, N_walkers=count)
        for field, value in edits.items():
            parameters, n = re.subn(rf"(?im)^[ \t]*{field}[ \t]*=.*$", f"{field} = {value}", parameters)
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
                require(all((folder / f"confout_{i}{suffix}").is_file() for i in range(count * args.ranks)),
                        "incomplete checkpoint")
            passed.append(name)
        except AssertionError as error:
            failures.append(f"{name} rc={process.returncode} {error}\n{out[-500:]}")
        return folder

    def saved(folder):
        return {p.name.replace("confout_", "confin_"): p.read_bytes() for p in folder.glob("confout_*")}

    with tempfile.TemporaryDirectory(prefix="rng-startup-", dir=".") as scratch:
        root = Path(scratch)
        reference = run("absent")
        restart = saved(reference)
        require(restart, "missing legacy fixture")
        run("resume", inputs=restart)
        run("marker", inputs={f"confin_{i}": b"#ALF_RESTART 2\n" for i in range(args.ranks)}, refuse="invalid legacy seed", seeds=False)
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
