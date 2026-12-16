#!/usr/bin/env bash
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
# Start a detached job. Pass the WAITING fields to alf-wait.sh file.
set -u

usage() {
  echo "usage: alf-run.sh <issue> <box, e.g. 45m> <workdir> -- <command...>" >&2
  exit 4
}

[[ $# -ge 5 && $4 == -- ]] || usage
issue=$1
box=$2
dir=$3
shift 4
[[ $issue =~ ^[[:alnum:]_-]+$ && $box =~ ^[1-9][0-9]*[smhd]$ ]] || usage
[[ -d $dir ]] || { echo "workdir $dir does not exist" >&2; exit 4; }

work=${ALF_WORK:-}
if [[ -z $work ]]; then
  common=$(git rev-parse --path-format=absolute --git-common-dir) || exit 4
  work=${common%/*}/.scratch
fi
mkdir -p "$work/$issue" || exit 4
parent=$(cd -- "$work/$issue" && pwd -P) || exit 4
job=$(mktemp -d "$parent/alf-$issue-XXXXXX") || exit 4
name=${job##*/}
cmd=$(printf '%q ' "$@")

# At the end of the box the job gets TERM, and KILL 30 seconds later if it is still there (rc 124, or 137 after KILL).
if command -v timeout >/dev/null; then
  timer=timeout
  set -- timeout -k 30 "$box" "$@"
elif command -v gtimeout >/dev/null; then
  timer=gtimeout
  set -- gtimeout -k 30 "$box" "$@"
else
  # Give the command its own process group so a shell's children stop too.
  timer=python3
  command -v python3 >/dev/null || { echo "need timeout, gtimeout or python3" >&2; exit 4; }
  set -- python3 -c '
import os, signal, subprocess, sys
box = sys.argv[1]
seconds = int(box[:-1]) * dict(s=1, m=60, h=3600, d=86400)[box[-1]]
try:
    job = subprocess.Popen(sys.argv[2:], start_new_session=True)
except OSError as exc:
    print(exc, file=sys.stderr)
    sys.exit(127 if isinstance(exc, FileNotFoundError) else 126)
try:
    rc = job.wait(timeout=seconds)
except subprocess.TimeoutExpired:
    os.killpg(job.pid, signal.SIGKILL)
    job.wait()
    sys.exit(124)
sys.exit(rc if rc >= 0 else 128 - rc)
' "$box" "$@"
fi
echo "Time box $box ($timer)" >&2

cd -- "$dir" || exit 4
# Pass arguments unchanged through the detached shell. Publish only a complete rc.
# shellcheck disable=SC2016
wrapper='
  # Claim the log exactly once, even if a slow screen starts after nohup. The one that has the log says who it is
  # (file runner): the other one exits and is not the runner.
  set -C
  exec > "$0/log" 2>&1 || exit 1
  id=$1
  shift
  [ "$id" = pid ] && id=pid:$$
  echo "$id" > "$0/runner.tmp" && mv "$0/runner.tmp" "$0/runner"
  "$@"
  echo "$?" > "$0/rc.tmp" && mv "$0/rc.tmp" "$0/rc"
'
start=$(date '+%Y-%m-%d %H:%M:%S %z')
if command -v screen >/dev/null && screen -dmS "$name" bash -uc "$wrapper" "$job" "$name" "$@"; then
  # Some screen versions detach successfully even when the session cannot start.
  sleep 1
fi
if [[ ! -e $job/log ]]; then
  nohup bash -uc "$wrapper" "$job" pid "$@" </dev/null >/dev/null 2>&1 &
fi
# The runner is the one that got the log; it writes its name (screen session or pid:<pid>) right after.
for _ in 1 2 3 4 5 6 7 8 9 10; do
  [[ -s $job/runner ]] && break
  sleep 1
done
if [[ ! -s $job/runner ]]; then
  echo "job did not start (no $job/runner)" >&2
  exit 1
fi
runner=$(head -n 1 "$job/runner")
[[ $runner == pid:* ]] && echo "${runner#pid:}" > "$job/pid"
echo "- $start started $name ($runner), box $box ($timer), cmd: ${cmd% }" >> "$parent/NOTES.md"
printf 'WAITING local %q %q %s\n' "$job/rc" "$job/log" "$runner"
