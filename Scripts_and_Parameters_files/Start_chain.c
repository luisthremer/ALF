#!/bin/bash
# This is a Bash script despite the historical .c suffix. Run it beside Sims and Start/.
Name=(Run Lx_R Ly_R  UH_R J_Red_R J_Rose_R J_Yellow_R J_Green_R  Beta_R Dtau_R NW_R NS_R NB_R CPU_R )
# Each entry runs in its own directory. A failed command returns to the Sims loop.
submit_entry() (
  if [ ! -e "$Dir" ]; then
    mkdir "$Dir" && cp Start/* "$Dir/" || exit 1
  else
    cp Start/parameters "$Dir/" || exit 1
  fi
  cd "$Dir" || exit 1

  # Run the restart script from this run directory before launching ALF.
  if [ -f out_to_in_temper.sh ]; then
    bash ./out_to_in_temper.sh || exit 1
  elif [ -f out_to_in.sh ] && ! ls Temp_*/confout_[0-9]* >/dev/null 2>&1; then
    bash ./out_to_in.sh || exit 1
  else
    # A first run or prepared input needs no move. Ignore logs and temporary files.
    for f in confout.manifest out_to_in.pending confout_[0-9]* Temp_*/confout_[0-9]*; do
      [ -e "$f" ] || continue
      case "$f" in
        confout.manifest|out_to_in.pending) ;;
        *) echo "${f##*/}" | grep -Eq '^confout_[0-9]+(\.g[0-9]+)?(\.h5)?$' || continue ;;
      esac
      echo "job: $f needs the matching out_to_in script (Temp_*: out_to_in_temper.sh) in this directory" >&2
      exit 1
    done
  fi

  for ((i=1; i<14; i++)); do
    sed "s/${Name[i]}/${Variable[i]}/" parameters > tmp && mv tmp parameters || exit 1
  done
  sed -e "s/DIR_R/$Dir/" -e "s/Name_R/$Dir/" job.sh > tmp && mv tmp job.sh || exit 1
  sbatch job.sh
)

failed=()
# The list ends at "stop", at a blank line or at the end of the file (a last line without newline counts).
while read -r -a Variable || [ "${#Variable[@]}" -gt 0 ]; do
  [ "${#Variable[@]}" -gt 0 ] && [ "${Variable[0]}" != stop ] || break
  [ "${Variable[0]}" = Y ] || continue

  # Keep existing run names, including the omission of .0 in the couplings and beta.
  export B_R_dir=${Variable[8]/.0/} U_R_dir=${Variable[3]/.0/}
  export J1_R_dir=${Variable[4]/.0/} J2_R_dir=${Variable[5]/.0/}
  export J3_R_dir=${Variable[6]/.0/} J4_R_dir=${Variable[7]/.0/}
  export Dir="Lx${Variable[1]}_Ly${Variable[2]}_JRe${J1_R_dir}_JRo${J2_R_dir}_JYe${J3_R_dir}_JGr${J4_R_dir}_U${U_R_dir}_B${B_R_dir}_dtau${Variable[9]}"
  echo "$Dir"
  submit_entry </dev/null || failed+=("$Dir")
done < Sims || exit 1

if [ "${#failed[@]}" -ne 0 ]; then
  echo "Start_chain: not started: ${failed[*]}" >&2
  exit 1
fi
