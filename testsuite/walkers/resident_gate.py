#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""A15 RULE gate. Count actual work independently of the acceleration plan.

A physical device is required when the caller selects device. The initial
device exercises the schedule and host BLAS without earning offload credit.
"""
import re
import tempfile
from pathlib import Path

import walker_reference as ref
from walker_gate import execute, make_text, prepare, with_group, with_scheme, with_walkers
from walker_reference import require


def setup(repo, root, label, width, case, *, ids=ref.SEEDS_BY_ID, edits=None, settings=None,
          resident=None, disabled=False, strict=True, experimental=True):
    """Make one independent serial text run. ID zero reads the last seed."""
    start = repo / "Scripts_and_Parameters_files/Start"
    pars = {**ref.COMMON, **case.edits, **(edits or {})}
    text, missing = make_text((start / "parameters").read_text(), pars)
    require(not missing, f"unknown parameters {missing}")
    text = with_group(with_scheme(with_walkers(text, len(ids)), case.scheme, 3), width, disabled)
    seeds = root / "input-seeds"
    seeds.write_text("".join(f"{seed}\n" for seed in reversed(ids)))
    directory = root / label
    prepare(directory, [text], seeds, 1, "serial")
    accel = directory / "accel"
    extra = []
    if resident is None:
        resident = width > 1 and not disabled
    if resident:
        extra.append("gpu_resident = .true.")
        if experimental:
            extra.append("allow_experimental = .true.")
    if strict and not disabled:
        extra.append("coverage_strict = .true.")
    extra.extend(settings or [])
    accel.write_text(accel.read_text().replace("\n/\n", "\n" + "\n".join(extra) + "\n/\n"))
    return directory


def record(text, name):
    lines = [line.strip() for line in text.splitlines() if line.strip().startswith(name + " ")]
    require(len(lines) == 1, f"expected one {name} row, got {lines}")
    words = lines[0][len(name):].split()
    require(all(word.count("=") == 1 for word in words), f"malformed {name}")
    row = dict(word.split("=") for word in words)
    require(len(row) == len(words), f"duplicate {name} field")
    return row


def expect(text, name, **expected):
    row = record(text, name)
    for field, value in expected.items():
        require(row.get(field) == str(value), f"{name} expected {field}={value}, got {row}")
    return row


def verify_batches(text, target, case, groups, nstm, eq, bins, width, updates):
    """Count operations in the static Hubbard fixtures at fixed walker work."""
    n, flavours = case.slices, case.flavours
    tau = case.edits["Ltau"]
    passes = groups * tau
    samples = (n + 1) * passes
    equal = eq * groups
    # Each sweep leg applies two sides of G and advances one UDV factor.
    # A tau slice advances its factor and four sides of displaced matrices.
    # Symm adds two half products per measured matrix, including both endpoints.
    hops = 6 * n * groups + 5 * n * passes
    if case.edits.get("Symm", True):
        hops += 2 * equal + 8 * samples
    hops *= flavours
    # The dense operator on the four-site ring still fits the small kernel.
    dense = not case.edits.get("Checkerboard", True) and case.sites > 8
    cgr = 2 * nstm * flavours * groups
    displaced = nstm * flavours * passes
    qr = 2 * (cgr + displaced)
    individual = target == "device" and re.search(r"(?m)^[ \t]*Backend ONEMKL[ \t]*$", text)
    separate = cgr + displaced if individual else 0
    if separate:
        expect(text, "GPU resident individual device calls", unmqr=separate * width)
    else:
        require("GPU resident individual device calls" not in text, "unexpected individual operation")
    expect(text, "GPU resident batches", qr=qr, cgr=cgr, flushes=bins, tau_samples=samples, hops=hops,
           dense_gemm=hops if dense and target == "device" else 0, updates=updates, wraps=updates * flavours,
           apply_q=qr - separate, stab_gemm=10 * cgr + 7 * displaced - 3 * separate,
           trsm=3 * (cgr + displaced) - separate,
           lu=displaced, inverse=displaced, tau_cgr=displaced)
    # Per member of each displaced solve, column norms and pivots of size n
    # and 2n, two QR signs, two scale checks and the displaced precision check.
    solver_bytes = 3 * case.sites * (8 + 4) + 2 * 4 + 2 * 32 + 72
    if target == "device":
        # Both solvers return two status words. Strided calls have no pointer lists.
        solver_bytes += 2 * 4
        if not individual:
            solver_bytes += (5 * 2 + 3) * 8
    expect(text, "GPU resident measurements", scalar=3 * equal, local=0, corr=3 * equal, tau_corr=3 * samples,
           reconstruction=0, tau_solver_bytes=solver_bytes * displaced * width)


def verify(text, target, width, case, *, bins=2, sweeps=1, owners=4, window=(1, 20), nwrap=6, disabled=False):
    require(text.count("FIN TIME:") == 1, "missing or repeated completion")
    require(not re.search(r"\b(?:nan|inf(?:inity)?)\b", text, re.I), "nonfinite info")
    schedule = "inactive" if disabled else ("resident" if width > 1 else "individual")
    target = "off" if disabled else target
    count = owners * bins * sweeps
    expect(text, "GPU execution plan", requested=width, owners=owners, schedule=schedule, target=target)
    expect(text, "GPU execution observed", schedule=schedule, target=target, sweeps=count)
    groups = count // width
    tau = case.edits["Ltau"]
    n = case.slices
    nstm = (n + nwrap - 1) // nwrap
    # Up measures 1..n inclusive, down n-1..0. Tau observes the two endpoints.
    eq = sum(window[0] <= t <= window[1] for t in [*range(1, n + 1), *range(n - 1, -1, -1)])
    ops = dict(propagate_slice=2*n, local_update=2*n*case.vertices, stabilise=2*nstm,
               measure_eq=eq, time_displaced=tau, measure_tau=(n+1)*tau)
    for slot, calls in ops.items():
        calls = 0 if disabled else groups * calls
        offload = width if calls and target == "device" else 0
        row = expect(text, f"GPU work {slot}", calls=calls, width=width if calls else 0, offload_width=offload)
        if slot in ("measure_eq", "measure_tau"):
            require(row.get("assisted") == ("yes" if calls else "no"), f"incorrect assistance for {slot}")
        if schedule == "individual" and slot == "time_displaced":
            require(row.get("assisted") == ("yes" if target == "device" and tau else "no"),
                    "missing or spurious time-displaced host pivot sort")
        if schedule == "resident":
            require(row.get("assisted") == ("yes" if calls and slot != "propagate_slice" else "no"),
                    f"incorrect assistance for {slot}")
    # Each Hubbard equal-time sample requests three complex scalar
    # reductions (kinetic, interaction, density). Groups fetch a pool.
    scalar_bytes = 16 * 3 * groups * eq if schedule == "individual" else 0
    # Each unfused individual wrap checks one matrix on each sweep leg.
    # Tau always compares G00, GTT, GT0 and G0T separately per flavour.
    precision_bytes = 0
    if schedule == "individual":
        limits = re.findall(r"(?m)^[ \t]*gpu_fuse_n\s*=\s*(\d+)\b", text)
        require(len(limits) == 1, "missing or repeated fusion limit")
        checks = 4 * tau + 2 * (case.sites > int(limits[0]))
        precision_bytes = 16 * checks * nstm * case.flavours * groups
    expect(text, "GPU mapped reductions", scalar_bytes=scalar_bytes, precision_bytes=precision_bytes)
    if disabled:
        return
    require(re.search(r"host-assisted\s+model signs and weights\s", text), "missing model bookkeeping")
    if tau:
        require(re.search(r"host-assisted\s+model weights \(time-displaced\)", text), "missing time-displaced weights")
    # Explicit standard scheme, no vertex blocks in these runs.
    proposals = count * 2 * n * case.vertices
    expect(text, "GPU local totals", proposals=proposals, ratios=proposals // width, passes=0, blocks=0)
    require("Host variants: 0 " in text, "unexpected host variant")
    require(re.findall(r"Sweeps \(walker sweeps\)\s*:\s*(\d+)", text) == [str(count)], "wrong sweep denominator")
    copies = re.findall(r"(?m)^[ \t]*(.+?)[ \t]+to (device|host)\s+(\d+)/(\d+)\s+(\d+)/(\d+)[ \t]*$", text)
    require(copies, "missing transfer table")
    for direction in ("host", "device"):
        selected = [row for row in copies if direction == row[1]]
        for column, heading in ((4, "Bytes at set-up"), (5, "Bytes per sweep")):
            total = sum(int(row[column]) for row in selected)
            found = re.findall(rf"{heading}.*?to {direction} (\d+)", text)
            require(found == [str(total)], f"unaccounted transfer to {direction} in {heading}")
    if width == 1:
        return
    matrix = 16 * case.sites ** 2 * case.flavours
    setup_g = [(int(c), int(b)) for name, d, c, _, b, _ in copies if name == "resident setup G" and d == "device"]
    require(setup_g == [(owners, owners * matrix)], f"wrong initial G transfer {setup_g}")
    require("host-assisted" in text, "unreported host assistance")
    require("loop over the walkers" not in text, "conflicting startup plan")
    for item, amount in (("slices done", 2*n), ("equal-time measurements", eq)):
        counts = re.findall(r"Walker groups, " + item + r" in one slot call per group:\s*(\d+)", text)
        require(counts == [str(amount * groups)], f"wrong group count for {item}: {counts}")
    sizes = {k: int(v) for k, v in record(text, "GPU resident memory").items()}
    require(sum(sizes[k] for k in ("shared", "state", "observables", "work", "backend")) == sizes["total"],
            "memory total mismatch")
    require(0 < sizes["total"] <= sizes["budget"], "memory budget exceeded")
    require(min(sizes[k] for k in ("shared", "state", "observables", "work")) > 0, "missing allocation")
    verify_batches(text, target, case, groups, nstm, eq, bins, width, proposals // width)
    for label, direction, words in (("resident local factors", "device", 2 * case.flavours),
                                    ("resident local determinants", "host", case.flavours),
                                    ("resident local decisions", "device", 2)):
        got = [(int(c), int(b)) for name, d, _, c, _, b in copies if name.strip() == label and direction == d]
        if proposals:
            require(got == [(proposals // width, 16 * words * proposals)], f"{label}: {got}")
        else:
            require(not got, f"inactive local step copied {label}")
    for name, _, _, calls, _, run in copies:
        if int(calls) and re.search(r"\b(?:G|GR|stack|UDV|UDW)\b", name, re.I):
            require(int(run) == 0, f"matrix transfer in sweep: {name}")
    return sizes


def check_mutations(text, target, width, case, **kwargs):
    def edit(row, key, wrong):
        field = f"{key}={record(text, row)[key]}"
        return re.sub(rf"(?m)^(\s*{row} .*)\b{field}\b", rf"\g<1>{key}={wrong}", text)

    changes = [edit("GPU work propagate_slice", "width", 1 if width > 1 else 2),
               edit("GPU work local_update", "offload_width", 0 if target == "device" else width),
               edit("GPU local totals", "proposals", 1), text.replace("FIN TIME:", "aborted")]
    missing = r"resident setup G " if width > 1 else r"G, before the device update "
    changes.append(re.sub(r"(?m)^ +"+missing+r".+\n", "", text))
    if width > 1:
        balanced = re.sub(r"(sweeps: to device \d+, to host )(\d+)",
                          lambda m: m[1]+str(int(m[2])+4096), text)
        changes += [edit("GPU work measure_eq", "calls", 1), edit("GPU work stabilise", "assisted", "no"),
                    balanced + "\n resident G               to host  0/1  0/4096\n",
                    re.sub(r"(sweeps: to device )\d+", r"\g<1>0", text)]
        for row in ("GPU resident batches", "GPU resident measurements"):
            for key, value in record(text, row).items():
                changes.append(edit(row, key, int(value) + 1))
    changes.append(edit("GPU mapped reductions", "scalar_bytes", 1))
    changes.append(edit("GPU mapped reductions", "precision_bytes", 1))
    changes.append(edit("GPU work measure_eq", "assisted", "no"))
    changes.append(edit("GPU work measure_tau", "assisted", "no" if case.edits["Ltau"] else "yes"))
    for damaged in changes:
        require(damaged != text, "ineffective mutation")
        try:
            verify(damaged, target, width, case, **kwargs)
        except ValueError:
            continue
        raise ValueError("missed damaged execution report")


def outputs(directory, rc, case, bins=2, owners=4, *, with_bins=False):
    text = (directory / "info").read_text() if (directory / "info").exists() else ""
    if rc or text.count("FIN TIME:") != 1 or (directory / "RUNNING").exists():
        raise ValueError(f"{directory.name} rc={rc}: {(directory / 'stdout').read_text()[-1600:]}")
    files = {path.name for path in directory.glob("confout*") if path.stat().st_size}
    require(files == {f"confout_{i}" for i in range(owners)}, f"wrong checkpoints {files}")
    values = ref.read_outputs(directory, case.outputs, bins, cells=case.sites, tau_points=case.slices+1,
                              dtau=case.edits.get("Dtau", ref.COMMON["Dtau"]))
    return (text, values) if with_bins else text


def run(args):
    repo, exe, root = (Path(s).resolve() for s in (args.repo, args.exe, args.work))
    root.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        gate(repo, exe, Path(tmp), args.resident)
        if args.resident_debug:
            debug_controls(repo, exe, Path(tmp))
    print("Resident execution coverage passed")
    return 0


def debug_controls(repo, exe, root):
    for setting, reason in (("gpu_uprof='1'", "resident slot timers unavailable"),
                            ("gpu_fault='upd'", "unsupported resident fault"),
                            ("gpu_vxb_dbg='1'", "resident vertex blocks unavailable"),
                            ("gpu_noupdate='1'", "resident updates disabled"),
                            ("gpu_noobs='1'", "device helpers required"),
                            ("gpu_selftest='3'", "unsupported resident self-test"),
                            ("sync_skip='resident setup G'", "missing transfer")):
        d = setup(repo, root, setting.split("=")[0], 2, ref.CASES["mz0"], edits=dict(Debug_file="debug"))
        (d / "debug").write_text(f"&DEBUG\n{setting}\n/\n")
        rc = execute(exe, d, None, 1)
        info = (d / "info").read_text()
        require(rc != 0 and reason in (d / "stdout").read_text() and "FIN TIME:" not in info
                and "GPU execution observed" not in info, f"missed {setting} refusal")
        print(f"{setting} refusal PASS")


def check_atomic(repo, exe, root):
    """No hopping operator. A slice visit alone must earn no launch credit."""
    case = ref.CASES["mz0"]
    for width in (1, 2):
        settings = ["gpu_vb=1"] if width == 2 else []
        directory = setup(repo, root, f"atomic-{width}", width, case, settings=settings,
                          edits=dict(ham_T=0., ham_chem=0., Phi_X=0.))
        info = outputs(directory, execute(exe, directory, None, 1), case)
        expect(info, "GPU work propagate_slice", calls=0, width=0, offload_width=0, assisted="no")
        expect(info, "GPU work local_update", calls=5120 // width, width=width, assisted="yes")
        if width == 2:
            expect(info, "GPU resident batches", hops=0, updates=2560)
            expect(info, "GPU resident settings", gpu_vb=1)
    print("Atomic limit passed")


def check_unfused(repo, exe, root, target):
    """The individual solver has separate precision maps above the fusion limit."""
    from resident_science import Hubbard

    for name in ("mz0", "su2_1"):
        case = Hubbard(dict(ref.COMMON, **ref.CASES[name].edits, L1=8, L2=8, Nwrap=10, Phi_X=0.))
        directory = setup(repo, root, f"unfused-{name}", 1, case)
        info = outputs(directory, execute(exe, directory, None, 1), case)
        expect(info, "GPU mapped reductions", precision_bytes=1024 if name == "mz0" else 1536)
        verify(info, target, 1, case, nwrap=10)
        check_mutations(info, target, 1, case, nwrap=10)
        print(f"{name} individual unfused PASS")


def gate(repo, exe, root, target):
    check_atomic(repo, exe, root)
    check_unfused(repo, exe, root, target)
    for width, name, disabled in ((2, "mz0", False), (4, "mz0", False), (2, "mz1", False),
                                  (4, "su2_1", False), (1, "mz0", False), (1, "mz1", False), (2, "mz0", True)):
        case = ref.CASES[name]
        window = (3, 18) if name == "su2_1" else (1, 20)
        edits = dict(LOBS_ST=window[0], LOBS_EN=window[1])
        directory = setup(repo, root, f"{name}-{width}-{disabled}", width, case, disabled=disabled, edits=edits)
        text = outputs(directory, execute(exe, directory, None, 1), case)
        verify(text, target, width, case, disabled=disabled, window=window)
        if not disabled:
            # MG15/#337 left complete output behind but aborted at teardown.
            try:
                outputs(directory, 134, case)
            except ValueError:
                pass
            else:
                raise ValueError("missed abnormal termination after complete output")
            check_mutations(text, target, width, case, window=window)
        print(f"{name} width={width} disabled={disabled} PASS")
    for label, name, width, kwargs, reason in (
            ("consent", "mz0", 2, dict(experimental=False), "gpu_resident is experimental"),
            ("inactive", "mz0", 2, dict(resident=True, disabled=True), "disabled by gpu_disable"),
            ("scheme", "delayed", 2, {}, "local scheme requires standard"),
            ("projector", "projector", 2, {}, "requires finite temperature"),
            ("strict", "mz0", 2, dict(settings=['measure = "host"']), "coverage_strict = .true."),
            ("host", "mz0", 2, dict(settings=['measure = "host"'], strict=False), "host measurement variant"),
            ("mix", "mixed", 2, {}, "local action"),
            ("hopd", "mz0", 2, dict(settings=["gpu_hopd=.true."]), "resident hopping excludes gpu_hopd"),
            ("width", "mz0", 3, {}, "must divide N_walkers"),
            ("opt-in", "mz0", 2, dict(resident=False), "walker_group_size > 1"),
    ):
        directory = setup(repo, root, label, width, ref.CASES[name], **kwargs)
        rc = execute(exe, directory, None, 1)
        log = (directory / "stdout").read_text()
        info = (directory / "info").read_text() if (directory / "info").exists() else ""
        require(rc != 0 and reason in log and "FIN TIME:" not in info and "GPU execution observed" not in info,
                f"{label} missing refusal {reason}: rc={rc} {log[-750:]}")
        print(f"{label} refusal PASS")
