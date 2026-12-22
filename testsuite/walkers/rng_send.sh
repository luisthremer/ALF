#!/bin/bash
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
# B15, operator dispatch after integration. Usage in .scratch/377/PLAN.md.
set -eo pipefail
umask 077
cd "$(dirname "$0")/../.."
action=${1:?stage}
shift
case "$action" in
    prepare|correctness|calibrate|run|repeat|profile|analyze|pack) ;;
    *) echo "unknown B15 stage" >&2; exit 2 ;;
esac
limit=$(timeout 10 python3 -B testsuite/walkers/rng_guard.py --seconds "$action")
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
        timeout $((limit + 600)) ssh "${ssh_options[@]}" maksim "
          set -eo pipefail
          umask 077
          if timeout 10 mkdir '$base' 2>/dev/null; then
              cd '$base' || exit 4
              timeout 180 cat >source.tgz
          else
              # A preflight refusal can leave the uploaded archive. Never replace a declaration.
              cd '$base' && test ! -e evidence && timeout 180 cmp - source.tgz || exit 4
          fi
          if test -e work; then
              timeout 120 tar -C work -dzf source.tgz || exit 4
          else
              incoming=\$(timeout 10 mktemp -d extract.XXXXXXXX)
              timeout 120 tar -C \"\$incoming\" -xzf source.tgz
              timeout 10 mv -T \"\$incoming\" work
          fi
          exec bash work/testsuite/walkers/rng_rtx.sh prepare '$sha' '$b11' '$b13'"
    exit
fi
digest=${1:?provide the published declaration hash}
[[ $digest =~ ^[0-9a-f]{64}$ ]]
shift
pins=()
for pin in "$@"; do
    [[ $pin =~ ^(correctness|calibrate|run|repeat|profile)=[0-9a-f]{64}$ ]] || exit 2
    pins+=("$pin")
done
timeout $((limit + 180)) ssh "${ssh_options[@]}" maksim "
  cd '$base' && exec bash work/testsuite/walkers/rng_rtx.sh '$action' '$digest' ${pins[*]}"
