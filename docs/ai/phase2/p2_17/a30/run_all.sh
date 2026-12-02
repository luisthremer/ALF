#!/bin/bash
# run_all.sh: every case of cases.tsv at NSweep 2 and 4 (plain), then one UPROF run (NSweep 4) per model family
cd "$HOME/alf-gpu/p217" || exit 1
for L in $(awk -F'\t' '$0 !~ /^#/ && NF >= 5 {print $1}' cases.tsv); do
  for NS in 2 4; do ./run_case.sh "$L" "$NS" plain; done
done
for L in $(awk -F'\t' '$0 !~ /^#/ && NF >= 5 && $1 ~ /-L1/ && !seen[$2]++ {print $1}' cases.tsv); do
  ./run_case.sh "$L" 4 uprof
done
echo ALL_DONE
