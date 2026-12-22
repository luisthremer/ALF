#!/bin/bash
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
# B15 receiver, launched by rng_send.sh inside the checkout's parent directory.
set -eo pipefail
umask 077
guard="$PWD/work/testsuite/walkers/rng_guard.py"
if [[ $1 != --guarded ]]; then
    # Start a new session *outside* the supervisor. Its deadline survives a lost ssh client.
    exec setsid --wait python3 -B "$guard" "$@"
fi
shift
[[ ${B15_LOCK_FD:-} =~ ^[0-9]+$ && /proc/self/fd/$B15_LOCK_FD -ef "$M4_ROOT/gpu.lock" ]] || exit 4
flock -n "$B15_LOCK_FD" || exit 4
check_idle() {
    timeout 30 python3 -B "$guard" --idle || exit 4
}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
base=$PWD
script="$base/work/testsuite/walkers/rng_bench.py"
case "$1" in
    prepare)
        [[ ! -e evidence ]] || exit 4
        jobs=3
        (
            cd work
            check_idle
            [[ $(timeout 10 git rev-parse HEAD) == "$2" && "$3" =~ ^[0-9a-f]{40}$ && "$3" != "$4" ]]
            timeout 10 git merge-base --is-ancestor b363700de40537e462b007bcbec7f0fb1cc6b798 "$3^2"
            for merge in "$3" "$4"; do timeout 10 git merge-base --is-ancestor "$merge" "$2"; done
            tracked=$(timeout 30 git status --porcelain --untracked-files=no)
            others=$(timeout 30 git ls-files --others)
            if [[ -n $tracked || -n $others ]]; then
                printf 'B15 prepare refused dirty checkout %s\nTracked changes:\n%s\nUntracked (including ignored):\n%s\n' \
                    "$PWD" "$tracked" "$others" >&2
                exit 4
            fi
            timeout 120 git archive --format=tar.gz "$2" Analysis Libraries Prog Scripts_and_Parameters_files config \
                configure.sh Makefile testsuite tools LICENSE LICENSES >../source.tgz
            check_idle
            # The declared machine names its build: PGI GPU=nvidia nvfortran, or SuperMUCNG2 GPU=intel ifx.
            read -r conf gpu fc < <(timeout 10 python3 -B testsuite/walkers/m4_machine.py --build)
            [[ -n $fc ]]
            CUDA_VISIBLE_DEVICES="" source configure.sh "$conf" noMPI NO-INTERACTIVE "$gpu" >../configure.log 2>../configure.err
            [[ $fc != nvfortran ]] || export ALF_FC=nvfortran
            check_idle
            CUDA_VISIBLE_DEVICES="" timeout 20m make -j"$jobs" all >../make.log 2>../make.err
            check_idle
            CUDA_VISIBLE_DEVICES="" timeout 3m cmake -S testsuite -B testsuite/check -DALF_RESIDENT_BENCHMARKS=ON >../cmake.log 2>../cmake.err
            check_idle
            CUDA_VISIBLE_DEVICES="" timeout 10m cmake --build testsuite/check -j"$jobs" --target 91-rng-bench rng-demand resident-seed-layout \
                >../targets.log 2>../targets.err
            timeout 30 python3 - "$2" "$3" "$4" "$fc" <<'PY'
import hashlib, json, os, subprocess, sys
from pathlib import Path
src = Path("../source.tgz")
record = dict(commit=sys.argv[1], merged=sys.argv[2:4], flags=os.environ["ALF_FLAGS_PROG"],
              compiler=subprocess.check_output([sys.argv[4], "--version"], text=True, timeout=15).strip(),
              machine=json.loads(os.environ["M4_MACHINE"]), allocation=json.loads(os.environ["M4_ALLOCATION"]),
              archive=hashlib.sha256(src.read_bytes()).hexdigest())
path = Path("../build.json")
if path.exists():
    if json.loads(path.read_text()) != record:
        sys.exit("B15: conflicting build")
else:
    with path.open("x") as f:
        json.dump(record, f)
PY
        )
        flags=$(timeout 5 python3 -c 'import json;print(json.load(open("build.json"))["flags"])')
        # Slurm can bind a three-core build more widely than a two-core measurement.
        cpu=$(timeout 5 python3 -c 'import json, os
pick = min if json.loads(os.environ["M4_MACHINE"])["access"] == "batch" else max
print(pick(os.sched_getaffinity(0)))')
        check_idle
        timeout 600 python3 -B "$script" declare evidence --commit "$2" --flags="$flags" --cpu "$cpu" \
            >declare.log 2>declare.err
        timeout 10 sha256sum source.tgz build.json evidence/declared.json
        ;;
    pack)
        echo "$2  evidence/declared.json" | timeout 10 sha256sum -c -
        # Preserve a failed acquisition too, but never silently package changes since analysis.
        rc=0
        python3 -B "$script" verify evidence "$2" "${@:3}" >verify.log 2>verify.err || rc=$?
        # A killed pack leaves only a private staging directory. Never replace a published archive.
        staging=$(timeout 10 mktemp -d pack.XXXXXXXX)
        timeout 60 mkdir "$staging/package"
        timeout 60 cp "$M4_ROOT"/b15-"$2"-* "$staging/package/"
        find evidence -type f -print0 | xargs -0 sha256sum >"$staging/inventory.sha"
        (cd "$staging" && find package -type f -print0 | xargs -0 sha256sum >>inventory.sha)
        tar czf "$staging/package.tgz" source.tgz build.json *.log *.err limits.jsonl evidence \
            -C "$staging" inventory.sha package
        package_hash=$(sha256sum "$staging/package.tgz")
        timeout 10 ln "$staging/package.tgz" package.tgz
        printf '%s  package.tgz\n' "${package_hash%% *}"
        exit "$rc"
        ;;
    analyze)
        # Keep the two JSON tables separate even for a failed measurement.
        rc=0
        python3 -B "$script" analyze evidence "$2" "${@:3}" >tables.log 2>analyze.err || rc=$?
        if [[ -s tables.log ]]; then
            timeout 60 sed -n '1p' tables.log >kernel-only.log
            timeout 60 sed -n '2p' tables.log >full-simulation.log
        fi
        exit "$rc"
        ;;
    correctness|calibrate|run|repeat|profile)
        # Unique logs also keep a refused invocation from truncating the first one.
        prefix=$(timeout 10 mktemp "$1.XXXXXXXX")
        rc=0
        python3 -B "$script" "$1" evidence "$2" "${@:3}" >"$prefix.log" 2>"$prefix.err" || rc=$?
        printf '%s exit %s. Logs in %s.log and %s.err\n' "$1" "$rc" "$prefix" "$prefix"
        timeout 10 tail -3 "$prefix.log"
        if [[ $rc != 0 ]]; then timeout 10 tail -5 "$prefix.err" >&2; fi
        exit "$rc"
        ;;
    *) exit 2 ;;
esac
