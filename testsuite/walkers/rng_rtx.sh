#!/bin/bash
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
# B15 receiver, launched by rng_send.sh inside the archive's parent directory.
set -eo pipefail
umask 077
source "$HOME/alf-gpu-check/env/nvhpc.sh"
export ALF_GPU_CC=cc89 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
base=$PWD
script="$base/work/testsuite/walkers/rng_bench.py"
case "$1" in
    prepare)
        (
            cd work
            export CUDA_VISIBLE_DEVICES=""
            source configure.sh PGI noMPI NO-INTERACTIVE GPU=nvidia >../configure.log 2>../configure.err
            timeout 20m make -j3 all >../make.log 2>../make.err
            timeout 3m cmake -S testsuite -B testsuite/check -DALF_RESIDENT_BENCHMARKS=ON >../cmake.log 2>../cmake.err
            timeout 10m cmake --build testsuite/check -j3 --target 91-rng-bench rng-demand resident-seed-layout \
                >../targets.log 2>../targets.err
            timeout 30 python3 - "$2" "$3" "$4" <<'PY'
import hashlib, json, os, sys
from pathlib import Path
src = Path("../source.tgz")
with open("../build.json", "x") as f:
    json.dump(dict(commit=sys.argv[1], merged=sys.argv[2:], flags=os.environ["ALF_FLAGS_PROG"],
                   archive=hashlib.sha256(src.read_bytes()).hexdigest()), f)
PY
        )
        flags=$(timeout 5 python3 -c 'import json;print(json.load(open("build.json"))["flags"])')
        cpu=$(timeout 5 python3 -c 'import os;print(max(os.sched_getaffinity(0)))')
        timeout 600 python3 -B "$script" declare evidence --commit "$2" --flags="$flags" --cpu "$cpu" \
            >declare.log 2>declare.err
        timeout 10 sha256sum source.tgz build.json evidence/declared.json
        ;;
    pack)
        echo "$2  evidence/declared.json" | timeout 10 sha256sum -c -
        timeout 60 mkdir package
        timeout 60 cp "$HOME"/alf-gpu-check/b15-"$2"-* package/
        timeout 12h find evidence package -type f -print0 | timeout 12h xargs -0 sha256sum >inventory.sha
        timeout 24h tar czf package.tgz source.tgz build.json *.log *.err inventory.sha package evidence
        timeout 4h sha256sum package.tgz
        ;;
    analyze)
        # Keep the two JSON tables separate even for a failed measurement.
        rc=0
        timeout 24h python3 -B "$script" analyze evidence "$2" >tables.log 2>analyze.err || rc=$?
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
        timeout --kill-after=30 6d python3 -B "$script" "$1" evidence "$2" >"$prefix.log" 2>"$prefix.err" || rc=$?
        printf '%s exit %s. Logs in %s.log and %s.err\n' "$1" "$rc" "$prefix" "$prefix"
        if [[ $1 == run ]]; then timeout 10 tail -1 "$prefix.log"; fi
        if [[ $rc != 0 ]]; then timeout 10 tail -5 "$prefix.err" >&2; fi
        exit "$rc"
        ;;
    *) exit 2 ;;
esac
