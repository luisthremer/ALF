#!/bin/bash
# run.sh amd|intel four|sixteen : the timing series of issue #452. Every ./probe call is under timeout.
cd "$(dirname "$0")"; export OMP_TARGET_OFFLOAD=MANDATORY
[ "$1" = intel ] && source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1
idle() {   # who else uses the card
  if [ "$1" = amd ]; then rocm-smi --showuse --showpids 2>/dev/null | grep -E "GPU use|^[0-9]+ |No KFD"
  else for p in $(pgrep -f 'probe|bench|ALF.out|ctest|t[0-9]+$'); do ls -l /proc/$p/fd 2>/dev/null | grep -q renderD && ps -o pid,user,etime,args -p $p | tail -1; done; echo "render-node users listed above (none = idle)"; fi; uptime; }
L4="A1 S2 B2 C2 D2 a1 s2 c2"
p() { echo; idle $H; timeout 280 ./probe "$@" 2>&1; }
H=$1
if [ "$2" = four ]; then
  p 256  4 10 0 5 5 0 $L4
  p 576  4 4  0 5 2 0 $L4
  p 1024 4 2  0 5 2 0 $L4
  p 1936 4 1  0 5 1 0 $L4
else
  p 256  16 4 0 5 2 0 A1 S2 B2 C2 S4 B4 C4
  p 576  16 2 0 5 2 0 A1 S2 B2 C2 S4 B4 C4
  p 1024 16 1 0 5 1 0 A1 S2 B2 C2 S4 B4 C4
  p 1936 16 1 0 5 1 0 A1 S2 C2 C4
fi
idle $H
