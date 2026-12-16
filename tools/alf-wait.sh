#!/usr/bin/env bash
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
# Manager only. Exit 0 passed, 1 failed (rc not 0, or the local runner is gone without rc), 2 wait expired,
# 3 unknown (also: a remote job with no rc, no process and no file change), 4 usage.
# INTERVAL sets the seconds between checks.
set -u

usage() {
  echo "usage: alf-wait.sh pr <number> <head-sha> [minutes]
       alf-wait.sh file <rc-file> <log> [minutes] [screen-name|pid:<pid>]
       alf-wait.sh remote <host> <run-dir relative to remote home> [minutes]" >&2
  exit 4
}

[[ $# -ge 3 && $# -le 5 ]] || usage
mode=$1
shift
[[ $mode == file || $# -le 3 ]] || usage
minutes=${3:-45}
interval=${INTERVAL:-240}
[[ $minutes =~ ^[0-9]+$ && $interval =~ ^[0-9]+$ ]] || usage
end=$(( $(date +%s) + 10#$minutes * 60 ))

expired() { [[ $(date +%s) -ge $end ]]; }
nap() {
  local left
  left=$(( end - $(date +%s) ))
  (( left > 10#$interval )) && left=$((10#$interval))
  (( left > 0 )) && sleep "$left"
  return 0
}

last_line() { tail -n 1 "$@" 2>/dev/null | cut -c1-200; }

runner_alive() {
  case "$1" in
    '') return 0 ;;
    pid:*) kill -0 "${1#pid:}" 2>/dev/null ;;
    *) screen -ls 2>/dev/null | awk -v name="$1" '
         { sub(/^[0-9]+\./, "", $1) }
         $1 == name && !/Dead/ { found=1 }
         END { exit !found }' ;;
  esac
}

case "$mode" in
file)
  rcf=$1
  log=$2
  runner=${4:-}
  while [[ ! -s $rcf ]]; do
    if ! runner_alive "$runner"; then
      sleep 2  # The runner may have written rc while we were checking.
      [[ -s $rcf ]] && break
      echo "RUNNER-GONE $runner (no rc file)"
      last_line "$log"
      exit 1
    fi
    if expired; then
      echo "TIMEOUT file $rcf"
      last_line "$log"
      exit 2
    fi
    nap
  done
  rc=$(head -n 1 "$rcf" | tr -dc '0-9')
  echo "FINISHED rc=$rc $rcf"
  last_line "$log"
  [[ $rc == 0 ]] && exit 0
  exit 1 ;;

pr)
  n=$1
  want=$2
  [[ $n =~ ^[0-9]+$ && $want =~ ^[0-9a-f]{7,40}$ ]] || usage
  checkout=${ALF_RUNNER:-}
  if [[ -z $checkout ]]; then
    checkout=$(git rev-parse --show-toplevel) || exit 3
  fi
  fail_re=${FAIL_RE:-'^REFUSED: PR #[0-9]+, head [0-9a-f]+: failing result block'}
  odd=0
  while :; do
    out=$( (cd "$checkout" && python3 testsuite/Release.tests/pipeline.py check --pr "$n") 2>&1)
    ok=$(grep -m 1 -E "^OK: PR #$n, head $want[0-9a-f]*:" <<< "$out")
    if [[ -n $ok ]]; then
      echo "OK pr $n head ${want:0:7}"
      cut -c1-200 <<< "$ok"
      exit 0
    fi
    failed=$(grep -E "$fail_re" <<< "$out" | grep -m 1 -E "^[A-Z]+: PR #$n, head $want[0-9a-f]*:")
    if [[ -n $failed ]]; then
      echo "FAILED pr $n head ${want:0:7}"
      cut -c1-200 <<< "$failed"
      exit 1
    fi
    if grep -qE '^(OK|REFUSED): PR #' <<< "$out"; then odd=0; else odd=$((odd + 1)); fi
    if (( odd >= 3 )); then
      echo "UNKNOWN pr $n (check printed neither OK nor REFUSED 3x)"
      last_line <<< "$out"
      exit 3
    fi
    if expired; then
      echo "TIMEOUT pr $n head ${want:0:7}"
      last_line <<< "$out"
      exit 2
    fi
    nap
  done ;;

remote)
  host=$1
  dir=${2%/}
  dir=${dir#"$HOME"/}
  dir=${dir#"~/"}
  [[ -n $host && $host != -* && -n $dir && $dir != /* ]] || usage
  # Read the path on stdin so it is neither shell code nor part of the probe's
  # own command line. Look for activity within the last 15 minutes.
  # shellcheck disable=SC2016
  probe='
    IFS= read -r dir || exit 1
    if [ -s "$dir/rc" ]; then
      echo "DONE $(head -n 1 "$dir/rc")"
    elif [ ! -d "$dir" ]; then echo NODIR
    elif pgrep -f -- "${dir##*/}" >/dev/null; then echo RUNNING
    elif [ -n "$(find "$dir" -mmin -15 2>/dev/null | head -n 1)" ]; then echo RUNNING
    else echo SILENT
    fi'
  fails=0
  dead=0
  while :; do
    if st=$(ssh -o BatchMode=yes -o ConnectTimeout=30 -o ServerAliveInterval=10 \
                -o ServerAliveCountMax=3 "$host" "$probe" <<< "$dir" 2>/dev/null) && [[ -n $st ]]; then
      fails=0
      case "$st" in
        DONE*)
          rc=$(printf '%s' "${st#DONE }" | tr -dc '0-9')
          echo "FINISHED rc=$rc $host:$dir"
          [[ $rc == 0 ]] && exit 0
          exit 1 ;;
        NODIR)
          echo "UNKNOWN remote $host $dir (folder missing: wrong path, or run fetched and removed)"
          exit 3 ;;
        SILENT*)
          # Not a failure: a job that computes for a long time without writing looks the same. Ask the scheduler.
          dead=$((dead + 1))
          if (( dead >= 2 )); then
            echo "UNKNOWN remote $host $dir (no rc, no process with the folder name, no file change 15 min: stopped or silent)"
            exit 3
          fi ;;
        *) dead=0 ;;
      esac
    else
      dead=0
      fails=$((fails + 1))
      if (( fails >= 3 )); then echo "UNKNOWN remote $host $dir (ssh failed 3x)"; exit 3; fi
    fi
    if expired; then echo "TIMEOUT remote $host $dir"; exit 2; fi
    nap
  done ;;
*) usage ;;
esac
