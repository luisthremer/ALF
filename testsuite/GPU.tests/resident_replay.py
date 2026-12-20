"""Replay each owner's scalar history, including a forced last comparison and a swapped decision."""
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def invoke(exe, mode, action, directory, *, must_fail=False):
    env = dict(os.environ, ALF_TEST_DEBUG=f"replay={action}")
    run = subprocess.run([exe, mode], cwd=directory, env=env, text=True, timeout=100, check=False,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(run.stdout, end="")
    if must_fail:
        if run.returncode == 0 or "mismatched replay state" not in run.stdout:
            raise RuntimeError("an exchanged replay position must change the reference")
    elif run.returncode or "slot-local-update-device test passed" not in run.stdout:
        raise RuntimeError(f"{mode} {action} failed")


def rows(path):
    data = [row.split() for row in path.read_text().splitlines()]
    if len(data) != 64:
        raise RuntimeError(f"expected four slices of 16 proposals in {path}")
    return data


def write(path, data):
    path.write_text("".join(" ".join(row) + "\n" for row in data))


def run_case(exe, suffix, directory):
    host = "group-reference" + suffix
    paths = [directory / f"replay_decisions_walker_{i}.txt" for i in range(4)]
    invoke(exe, host, "record", directory)
    recorded = [rows(path) for path in paths]
    if not all(any(len({owner[j][1] for owner in recorded}) > 1 for j in indices)
               for indices in (range(32), range(32, 64))):
        raise RuntimeError("missing simultaneous acceptance and rejection")
    for flip in (False, True):
        if flip:
            changed = [row.copy() for row in recorded[3]]
            changed[-1][1] = str(1 - int(changed[-1][1]))
            write(paths[3], changed)
            invoke(exe, host, "replay", directory)
        for width in ("", "-four"):
            invoke(exe, "group-replay" + suffix + width, "replay", directory)
            for i, original in enumerate(recorded):
                checked = rows(directory / f"replay_check_walker_{i}.txt")
                for j, ((site, toggle, ref), (got, forced, natural, weight)) in enumerate(zip(original, checked)):
                    expected = str(1 - int(toggle)) if flip and i == 3 and j == 63 else toggle
                    if (got, forced, natural) != (site, expected, toggle):
                        raise RuntimeError(f"decision mismatch at owner {i}, row {j+1}")
                    if not math.isclose(float(weight), float(ref), rel_tol=1e-11, abs_tol=1e-11):
                        raise RuntimeError(f"wrong unforced weight at owner {i}, row {j+1}")
    swapped = [row.copy() for row in recorded[0]]
    other = next(j for j in range(1, 16) if swapped[j][1] != swapped[0][1])
    swapped[0], swapped[other] = swapped[other], swapped[0]
    write(paths[0], swapped)
    invoke(exe, "group-replay" + suffix, "replay", directory, must_fail=True)
    print("PASS 4 IDs, 256 weights, both directions, widths 2/4, one forced decision, swapped rows detected")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as work:
        run_case(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "", Path(work))
