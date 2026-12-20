"""A failed launch or an unrelated crash must not satisfy a refusal test."""
import subprocess
import sys

mode = sys.argv[1]
message = {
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
if result.returncode == 0 or f"Resident group: {message}" not in result.stdout:
    raise SystemExit(f"expected a controlled refusal for {mode}")
if mode == "capacity" and not all(s in result.stdout for s in ("width=2", "bytes=", "budget=")):
    raise SystemExit("missing allocation diagnostic")
