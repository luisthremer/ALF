#!/bin/bash
# Ticket 302c-2 round 4 (development only), on intel: copy round 3's binaries (d3e82a36) and round 2's binary128 programs from t302c-2c/bin to
# t302c-2d/bin (read-only source), check the sha256 against the expected values -> logs/bins.txt.  One oracle, one ALF binary per path.
S=$HOME/alf-gpu/work/t302c-2c/bin; W=$HOME/alf-gpu/work/t302c-2d; cd $W || exit 1; mkdir -p bin logs tmp; export TMPDIR=$W/tmp
declare -A X=( [ALF_in_def_pp.out]=b733d958 [ALF_in_log.out]=dd6b3580 [qref_pp.out]=1f6b993f [qref_log.out]=0b3ba8da )
for f in "${!X[@]}"; do
  [ -f $S/${f%.out}.src.sha256 ] && cp -p $S/${f%.out}.src.sha256 bin/   # qref_*.src.sha256 (source hash the proc step checks)
  for e in "" .sha256 .srcstate .srctree .buildinfo; do [ -f $S/$f$e ] && cp -p $S/$f$e bin/; done
  h=$(sha256sum bin/$f | cut -d' ' -f1); [ "${h:0:8}" = "${X[$f]}" ] && r=OK || r=MISMATCH
  echo "$r $f $h (expected ${X[$f]}...)"; [ $r = OK ] || exit 1
done | tee logs/bins.txt
for f in ALF_in_def_pp.out ALF_in_log.out; do [ "$(sha256sum bin/$f | cut -d' ' -f1)" = "$(cut -d' ' -f1 bin/$f.sha256)" ] || { echo ".sha256 file of $f differs"; exit 1; }; done
for f in qref_pp.out qref_log.out; do [ -f bin/$f.sha256 ] || sha256sum bin/$f > bin/$f.sha256; done
