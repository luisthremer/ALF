"""A failed launch or an unrelated crash must not satisfy a refusal test."""
import subprocess
import sys
import tempfile
from pathlib import Path


def check_build(mode, command):
    """Run the production binary. A build refusal must precede any completed work."""
    repo = Path(__file__).resolve().parents[2]
    sys.path.insert(0, str(repo / "testsuite/walkers"))
    import resident_gate
    import walker_reference as ref

    reason = {
        "build-legacy": "STAB1/STAB2",
        "build-storage": "grouped stabilisation requires default storage",
        "build-mpi": "resident execution requires a serial build",
    }[mode]
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
        for name in ("mz0", "su2_1"):
            d = resident_gate.setup(repo, Path(tmp), name, 2, ref.CASES[name])
            result = subprocess.run(command, cwd=d, text=True, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, timeout=90)
            info = (d / "info").read_text() if (d / "info").exists() else ""
            # A launcher can turn a signal into a positive process status.
            crashed = "Program received signal" in result.stdout or "BAD TERMINATION" in result.stdout
            if (crashed or not 0 < result.returncode < 126 or "Terminating program" not in result.stdout
                    or f"Resident group: {reason}" not in result.stdout or any(d.glob("confout*"))
                    or "FIN TIME:" in info or "GPU execution observed" in info):
                raise SystemExit(f"{name} missing refusal {reason}: rc={result.returncode} {result.stdout[-750:]}")
            print(f"{name} refusal PASS: {reason}")


mode = sys.argv[1]
if mode.startswith("build-"):
    check_build(mode, sys.argv[2:])
    sys.exit(0)
message = {
    "groupeq-dest": "crossed scalar destination",
    "groupeq-bin": "missing measurement transfer",
    "groupeq-unflushed": "unflushed measurements",
    "grouptau-origin": "wrong measurement time",
    "grouptau-clock": "wrong measurement time",
    "grouptau-cross": "wrong time-displaced matrix",
    "grouptau-dest": "crossed tau destination",
    "grouptau-nt": "invalid measurement displacement",
    "groupeq-layout": "mismatched observable pool",
    "groupeq-dims": "wrong measurement dimensions",
    "groupeq-live": "measurement tables still mapped",
    "groupeq-cross": "wrong measurement owner",
    "groupeq-flush": "pending work",
    "groupeq-skip": "missing measurement transfer",
    "group-unfinished": "unfinished proposal",
    "group-action": "local action",
    "group-philox-input": "missing Philox request transfer",
    "group-philox-output": "missing Philox result transfer",
    "group-skip": "missing transfer",
    "group-order": "unfinished proposal",
    "group-owner": "wrong local owner",
    "group-pending": "unfinished proposal",
    "group-proposal": "mismatched proposal",
    "group-draw": "pending decision",
    "group-continuous": "local operator",
    "group-delayed": "local scheme",
    "reject-tau-schedule": "mismatched tau intervals",
    "reject-tau-inactive": "inactive tau pass",
    "reject-tau-scale": "non-finite QR input, walker=1 flavour=2",
    "reject-tau-fault": "grouped tau fault not supported",
    "reject-tau-selftest": "grouped tau self-test not supported",
    "reject-tau-slot": "no resident time-displaced variant",
    "reject-tau-observer": "no resident tau measurement",
    "reject-tau-busy": "tau pass already active",
    "reject-tau-lu": "tau LU factorisation failed, walker=1 flavour=2",
    "reject-tau-owner": "inactive member",
    "reject-tau-dropped": "Group tau test: missing or repeated time",
    "reject-tau-swap": "Group tau test: wrong view",
    "reject-tau-imag": "Group tau test: imaginary GT0 mismatch at k=2 f=1 t=4",
    "reject-tau-sync": "missing tau precision transfer",
    "reject-h2": "non-finite CGR, walker=1 flavour=2",
    "reject-factor": "LU factorisation failed, walker=1 flavour=2",
    "reject-incomplete-tau": "incomplete tau pass",
    "reject-capability": "inactive member",
    "reject-projector": "grouped stabilisation requires finite temperature",
    "reject-host": "no resident stabilisation variant",
    "reject-nonfinite": "Green function B contains NaN or Inf",
    "reject-guard": "is exceeding the threshold",
    "reject-lane": "wrong stabilisation owner",
    "reject-interval-tau": "wrong tau interval",
    "reject-check": "tracked phase differs from LU, walker=1 flavour=2",
    "reject-pack": "invalid initial UDV, walker=1 flavour=1",
    "reject-step": "wrong stabilisation interval",
    "reject-stale": "untracked stack entry, walker=1 flavour=2",
    "reject-tau": "incomplete sweep before tau",
    "reject-swap": "stack product mismatch",
    "reject-restore": "stack product mismatch",
    "reject-phase-sync": "missing stabilisation transfer",
    "reject-qr-sync": "missing stabilisation transfer",
    "reject-qr-size": "size overflow in array index",
    "reject-bgs": "grouped stabilisation requires Householder QR",
    "reject-layout": "grouped stabilisation requires default storage",
    "reject-zero": "invalid QR scale, walker=103 flavour=2",
    "reject-nan": "non-finite QR input, walker=103 flavour=2",
    "crossed": "crossed group",
    "crossed-u": "wrong working factor",
    "crossed-gap": "wrong working factor",
    "mixed": "mapping already live",
    "skip": "missing transfer",
    "overflow": "size overflow",
    "nofields-size": "size overflow in field columns",
    "negative-fields": "invalid layout",
    "sum": "size overflow",
    "short": "incomplete group",
    "capacity": "insufficient device memory",
    "setup": "incomplete setup",
    "partial": "incomplete setup",
    "flavour": "wrong flavour",
    "namespace": "wrong owner",
    "duplicate": "wrong owner",
    "shrink": "incomplete group",
    "reuse": "stale range",
    "pending": "pending work",
    "teardown": "pending work",
    "stale": "stale range",
}[mode]
result = subprocess.run([*sys.argv[2:], mode], text=True, stdout=subprocess.PIPE,
                        stderr=subprocess.STDOUT, timeout=90, check=False)
print(result.stdout)
expected = f"Resident group: {message}"
if mode in ("reject-guard", "reject-nonfinite") or message.startswith("Group tau test: "):
    expected = message
if result.returncode == 0 or expected not in result.stdout:
    raise SystemExit(f"expected a controlled refusal for {mode}")
if mode == "capacity" and not all(s in result.stdout for s in ("width=2", "bytes=", "budget=")):
    raise SystemExit("missing allocation diagnostic")
if mode == "reject-h2" and not all(s in result.stdout for s in ("largest finite scales", "E+220", "LOG")):
    raise SystemExit("missing scale diagnostic")
