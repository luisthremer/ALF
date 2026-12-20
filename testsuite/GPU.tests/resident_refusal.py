"""A failed launch or an unrelated crash must not satisfy a refusal test."""
import subprocess
import sys

mode = sys.argv[1]
message = {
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
