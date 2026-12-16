#!/usr/bin/env bash
# Fortitude on new code only (luisthremer/ALF#218, #228).
# Usage: tools/lint_new_code.sh [BASE_REF]
# Lints every changed/added *.F90|*.f90 under Prog/ and Libraries/ at HEAD and at BASE (same relative path, so the
# excludes and per-file-ignores of tools/fortitude.toml apply). Fails (exit 1) only if a file has MORE hits of a rule at
# HEAD than at BASE. Legacy hits never fail. BASE default: merge-base of HEAD and origin/Code-modularity-GPU-luis.
set -uo pipefail
cd "$(git rev-parse --show-toplevel)"
ROOT=$PWD
# the rule set (tier 1); without it Fortitude would silently run its default rules, so a missing file is an error
CONFIG="$ROOT/tools/fortitude.toml"
[ -f "$CONFIG" ] || { echo "lint_new_code: $CONFIG missing"; exit 1; }
FORT=${FORTITUDE:-fortitude}
if ! command -v "$FORT" >/dev/null 2>&1; then
  if [ -n "${CI:-}" ]; then echo "fortitude missing in CI"; exit 1; fi
  echo "lint_new_code: fortitude not installed (pip install fortitude-lint==0.10.1); skipping"; exit 0
fi
BASE=${1:-}
if [ -z "$BASE" ]; then
  BASE=$(git merge-base HEAD origin/Code-modularity-GPU-luis 2>/dev/null) || {
    echo "lint_new_code: no base found (give BASE_REF); skipping"; exit 0; }
fi
BASE=$(git rev-parse "$BASE^{commit}") || exit 1
# on the integration branch itself the merge-base is HEAD: compare with the first parent instead
if [ "$BASE" = "$(git rev-parse HEAD)" ] && [ -z "${1:-}" ]; then BASE=$(git rev-parse HEAD~1 2>/dev/null || echo "$BASE"); fi
files=$(git diff --name-only --diff-filter=AMR "$BASE" HEAD -- 'Prog/*.F90' 'Prog/*.f90' 'Libraries/*.F90' 'Libraries/*.f90')
[ -z "$files" ] && { echo "lint_new_code: no changed Fortran files vs $BASE"; exit 0; }

TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
mkdir -p "$TMP/base"
# counts: "<rule> <n>" lines
counts() { # dir relpath
  (cd "$1" && "$FORT" check --config "$CONFIG" --output-format concise "$2" 2>/dev/null \
    | grep -E ': [A-Z]+[0-9]+ ' | sed -E 's/.*: ([A-Z]+[0-9]+) .*/\1/' | sort | uniq -c | awk '{print $2, $1}')
}
fail=0
while IFS= read -r f; do
  [ -z "$f" ] && continue
  mkdir -p "$TMP/base/$(dirname "$f")"
  rm -f "$TMP/base/$f"
  git show "$BASE:$f" > "$TMP/base/$f" 2>/dev/null || true
  head=$(counts "$ROOT" "$f")
  if [ -s "$TMP/base/$f" ]; then base=$(counts "$TMP/base" "$f"); else base=""; fi
  while read -r rule n; do
    [ -z "$rule" ] && continue
    b=$(printf '%s\n' "$base" | awk -v r="$rule" '$1==r{print $2}'); b=${b:-0}
    if [ "$n" -gt "$b" ]; then
      echo "NEW HITS in $f: $rule $b -> $n"
      (cd "$ROOT" && "$FORT" check --config "$CONFIG" --output-format concise --select "$rule" "$f" 2>/dev/null | grep -E ': [A-Z]+[0-9]+ ')
      fail=1
    fi
  done <<< "$head"
done <<< "$files"
[ $fail -eq 0 ] && echo "lint_new_code: OK (no new hits vs $BASE)"
exit $fail
