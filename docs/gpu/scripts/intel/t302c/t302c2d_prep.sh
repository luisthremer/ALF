#!/bin/bash
# Ticket 302c-2 round 4, on intel: run directories of the fresh seed sets dev19..dev31 (t302c2_prep.sh with T302C2_W=t302c-2d), and the check that
# every seeds file is distinct (sha256) from every seeds file of rounds 1-3 and from the other new sets -> logs/seeds_distinct.txt (exit 1 if not).
# (beta 4 and beta 10 configs of one set share one seeds file, so distinctness among the new sets is judged per set.)
W=$HOME/alf-gpu/work/t302c-2d; cd $W || exit 1; export TMPDIR=$W/tmp T302C2_W=$W
for n in $(seq 19 31); do bash t302c2_prep.sh dev$n hub12x12_cb_p hub12x12_cb_b10_p; done > logs/prep.txt 2>&1
old=$(for f in $HOME/alf-gpu/work/t302c-2/runs/*/*/seeds $HOME/alf-gpu/work/t302c-2b/runs/*/*/seeds $HOME/alf-gpu/work/t302c-2c/runs/*/*/seeds; do sha256sum $f | cut -d' ' -f1; done | sort -u)
bad=0; : > tmp/newsha.txt
{ echo "earlier distinct seeds files (rounds 1-3, any set and config): $(echo "$old" | wc -l)"
  for n in $(seq 19 31); do for c in hub12x12_cb_p hub12x12_cb_b10_p; do
      h=$(sha256sum runs/dev$n/$c/seeds | cut -d' ' -f1); echo "dev$n $c $h" >> tmp/newsha.txt
      if echo "$old" | grep -q "^$h$"; then echo "DUPLICATE of an earlier seeds file: dev$n $c $h"; bad=1; fi
  done; done
  awk '{print $1, $2, substr($3,1,16)}' tmp/newsha.txt
  echo "distinct seeds files among the 13 new sets (beta 4 config): $(awk '$2=="hub12x12_cb_p"{print $3}' tmp/newsha.txt | sort -u | wc -l) of 13"
  [ "$(awk '$2=="hub12x12_cb_p"{print $3}' tmp/newsha.txt | sort -u | wc -l)" = 13 ] || bad=1
  [ $bad = 0 ] && echo "ALL NEW SEEDS FILES DISTINCT FROM ROUNDS 1-3 AND FROM EACH OTHER" || echo "SEED CLASH"; } | tee logs/seeds_distinct.txt
[ $bad = 0 ]
