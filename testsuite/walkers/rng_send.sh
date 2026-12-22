#!/bin/bash
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
# B15, operator dispatch after integration. Usage in .scratch/377/PLAN.md.
set -eo pipefail
umask 077
cd "$(dirname "$0")/../.."
action=${1:?stage}
shift
sha=$(timeout 10 git rev-parse HEAD)
base="alf-gpu-check/gate/b15-$sha"
ssh_options=(-o BatchMode=yes -o ConnectTimeout=10 -o StrictHostKeyChecking=yes -o ServerAliveInterval=20 -o ServerAliveCountMax=4)
if [[ $action == prepare ]]; then
    b11=${1:?provide the B11 integration merge commit}
    b13=ddd7fa9a187dd9daa2e1aa6260f4c8764d7d886a
    [[ $b11 =~ ^[0-9a-f]{40}$ && $b11 != "$b13" ]]
    timeout 10 git rev-parse --verify "$b11^2" >/dev/null
    timeout 10 git merge-base --is-ancestor b363700de40537e462b007bcbec7f0fb1cc6b798 "$b11^2"
    for merge in "$b11" "$b13"; do timeout 10 git merge-base --is-ancestor "$merge" "$sha"; done
    test -z "$(timeout 10 git status --porcelain --untracked-files=no)"
    timeout 10 git cat-file -e "$sha:testsuite/walkers/rng_rtx.sh"
    # This stream contains committed files only. No local builds, credentials or scratch files.
    timeout 120 git archive --format=tar.gz "$sha" Analysis Libraries Prog Scripts_and_Parameters_files config \
        configure.sh Makefile testsuite tools LICENSE LICENSES |
        timeout 3600 ssh "${ssh_options[@]}" maksim "
          set -eo pipefail
          umask 077
          timeout 10 mkdir '$base' || exit 4
          cd '$base' || exit 4
          timeout 180 cat >source.tgz
          timeout 10 mkdir work
          timeout 120 tar -C work -xzf source.tgz
          timeout 3000 bash work/testsuite/walkers/rng_rtx.sh prepare '$sha' '$b11' '$b13'"
    exit
fi
case "$action" in
    correctness|calibrate|run|repeat|profile|analyze|pack) ;;
    *) echo "unknown B15 stage" >&2; exit 2 ;;
esac
digest=${1:?provide the published declaration hash}
[[ $digest =~ ^[0-9a-f]{64}$ ]]
timeout 608400 ssh "${ssh_options[@]}" maksim "
  cd '$base' && timeout --kill-after=60 7d setsid --wait bash work/testsuite/walkers/rng_rtx.sh '$action' '$digest'"
