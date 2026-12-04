#!/bin/bash
# Ticket 302c-2 round 4 (development only), on intel: the QREF run sequence, unattended (decision 36), one GPU run at a time (flock in
# t302c2_run.sh), each processed before the next (t302c2d_chain.sh).  -> logs/queue.txt.  Binaries of round 3 (d3e82a36), copied by t302c2d_bins.sh.
#   Seeds: fresh dev sets dev19..dev31 (prepared by t302c2d_prep.sh; each seeds sha256 checked distinct from every seeds file of rounds 1-3)
#   main  beta 4: dev19, dev20 (both paths)  -> with round 2's dev5, dev6: 4 sets per path
#   ctl   beta 4:  dev21 def 4e-15 | dev22 LOG 1e-14 | dev23 LOG 1e-14 AT 0:2 | dev24 and dev25 def 1e-14 AT 0:2
#         beta 10: dev26 def 1e-14 | dev27 def 1e-14 AT 0:2 | dev28 LOG 3e-14 | dev29 LOG 3e-14 AT 0:2 | dev30 eps 1e-11 (both paths) |
#                  dev31 localized 2e-12 AT 2:2 (both paths)
#   usage: t302c2d_queue.sh [STEP...]   (default: main ctl)
cd ~/alf-gpu/work/t302c-2d || exit 1; export TMPDIR=$PWD/tmp
q() { echo "phase $* start $(date -Is)" >> logs/queue.txt; bash t302c2d_chain.sh "$@"; local rc=$?; echo "phase $* end rc=$rc $(date -Is)" >> logs/queue.txt
      [ $rc = 0 ] || { echo "QUEUE STOPPED (rc $rc) $(date -Is)" >> logs/queue.txt; exit 1; }; }
for step in ${@:-main ctl}; do case $step in
main)
  q main 4 dev19 dev20 ;;
ctl)
  q flt 4 def dev21 4e-15
  q flt 4 log dev22 1e-14
  q fltat 4 log dev23 0:2 1e-14
  q fltat 4 def dev24 0:2 1e-14
  q fltat 4 def dev25 0:2 1e-14
  q flt 10 def dev26 1e-14
  q fltat 10 def dev27 0:2 1e-14
  q flt 10 log dev28 3e-14
  q fltat 10 log dev29 0:2 3e-14
  for p in def log; do q flt 10 $p dev30 1e-11; done
  for p in def log; do q fltat 10 $p dev31 2:2 2e-12; done ;;
*) echo "bad step $step" >> logs/queue.txt; exit 1 ;;
esac; done
echo "QUEUE DONE $(date -Is)" >> logs/queue.txt
