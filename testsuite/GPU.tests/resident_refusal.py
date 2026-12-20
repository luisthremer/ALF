"""A failed launch or an unrelated crash must not satisfy a refusal test."""
import subprocess
import sys

mode = sys.argv[1]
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
    "group-skip": "missing transfer",
    "group-order": "unfinished proposal",
    "group-owner": "wrong local owner",
    "group-pending": "unfinished proposal",
    "group-proposal": "mismatched proposal",
    "group-draw": "pending decision",
    "group-continuous": "local operator",
    "group-delayed": "local scheme",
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
expected = message if mode in ("reject-guard", "reject-nonfinite") else f"Resident group: {message}"
if result.returncode == 0 or expected not in result.stdout:
    raise SystemExit(f"expected a controlled refusal for {mode}")
if mode == "capacity" and not all(s in result.stdout for s in ("width=2", "bytes=", "budget=")):
    raise SystemExit("missing allocation diagnostic")
if mode == "reject-h2" and not all(s in result.stdout for s in ("largest finite scales", "E+220", "LOG")):
    raise SystemExit("missing scale diagnostic")
