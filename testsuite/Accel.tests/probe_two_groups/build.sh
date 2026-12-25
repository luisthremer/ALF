#!/bin/bash
# build.sh amd|intel : builds ./probe and ./probe_devaddr next to the sources with plain OpenMP offload, no vendor library.
# glist is explicit-shape on purpose: amdflang 23.0.0git at -O3 versions loops over an assumed-shape dummy (stride 1
# or not) on the host only; a target region inside such a loop is then duplicated and the program asks the device image
# for "<region>_1" (HSA_STATUS_ERROR_INVALID_SYMBOL_NAME). -fno-version-loops-for-stride avoids it as well.
set -e; cd "$(dirname "$0")"
case "$1" in
  amd)   F="amdflang -cpp -O3 -fopenmp --offload-arch=gfx90a" ;;
  intel) set +e; source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1; set -e
         F="ifx -fpp -O3 -qopenmp -fopenmp-targets=spir64" ;;
  *) echo "amd|intel"; exit 2 ;;
esac
$F -c probe_mod.F90; $F -c probe.F90; $F probe_mod.o probe.o -o probe
F="$F -DPROBE_DEVADDR"; $F -c probe_mod.F90; $F -c probe.F90; $F probe_mod.o probe.o -o probe_devaddr
