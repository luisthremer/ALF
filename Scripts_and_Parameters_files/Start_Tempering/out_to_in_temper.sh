#!/bin/bash
shopt -s extglob

out_to_in()
{
  if [ -e confout_0.h5 ]  && [ -e confout_0 ]; then
    >&2 echo "out_to_in.sh: Both plain text and HDF5 configuration present. Please remove one of them."
    exit 1
  fi
  
  if [ -e confout_0.h5 ]; then
    for file_out in confout_+([0-9]).h5; do
      file_in=${file_out/out/in}
      echo "mv $file_out to $file_in"
      mv "$file_out" "$file_in"
    done
  elif [ -e confout_0 ]; then
    for file_out in confout_+([0-9]); do
      file_in=${file_out/out/in}
      echo "mv $file_out to $file_in"
      mv "$file_out" "$file_in"
    done
  fi
}

# >>> restart sets (#373): the same text in every out_to_in script
# A set written in the version 2 format is a manifest and the files it names. out_to_in.pending exists
# while inputs are being replaced; ALF refuses to start then, and running this script again finishes.
sets_fail() { >&2 echo "out_to_in: $*"; exit 1; }

sets_lines() {   # <manifest>: "folder id generation suffix" per owner
  awk '$1 == "owner" { print $5, $3, $4, $6 }' "$1"
}

sets_file() {    # <confin|confout> <folder> <id> <generation> <suffix>
  local name="$2/$1_$3.g$4"
  [ "$5" = h5 ] && name="$name.h5"
  echo "$name"
}

sets_to_in() {   # the output is a version 2 set
  local folder id gen suffix from to old
  if [ -e confout.manifest ]; then
    if [ -e confin.manifest ] && [ ! -e confin.manifest.old ]; then
      cp confin.manifest confin.manifest.old.tmp && mv confin.manifest.old.tmp confin.manifest.old || sets_fail "cannot copy confin.manifest"
    fi
    while read -r folder id gen suffix; do
      from=$(sets_file confout "$folder" "$id" "$gen" "$suffix"); to=$(sets_file confin "$folder" "$id" "$gen" "$suffix")
      if [ -e "$from" ]; then mv "$from" "$to" || sets_fail "cannot move $from"
      elif [ ! -e "$to" ]; then sets_fail "$from is missing"; fi
      # A plain input of the same owner is replaced by this set.
      for old in "confin_$id" "confin_$id.h5"; do
        if [ -e "$folder/$old" ]; then mv "$folder/$old" "$folder/replaced.$old" || sets_fail "cannot move $folder/$old"; fi
      done
    done < <(sets_lines confout.manifest)
    mv confout.manifest confin.manifest || sets_fail "cannot rename confout.manifest"
  fi
}

sets_drop_old() {   # remove what only the previous input manifest names
  local folder id gen suffix file keep=""
  [ -e confin.manifest.old ] || return 0
  if [ -e confin.manifest ]; then
    while read -r folder id gen suffix; do keep="$keep $(sets_file confin "$folder" "$id" "$gen" "$suffix") "; done < <(sets_lines confin.manifest)
  fi
  while read -r folder id gen suffix; do
    file=$(sets_file confin "$folder" "$id" "$gen" "$suffix")
    case "$keep" in *" $file "*) ;; *) rm -f "$file" || sets_fail "cannot remove $file" ;; esac
  done < <(sets_lines confin.manifest.old)
  rm -f confin.manifest.old || sets_fail "cannot remove confin.manifest.old"
}

sets_drop_previous() {   # remove what only confout.manifest.previous names, then that file
  local folder id gen suffix file keep="" current
  [ -e confout.manifest.previous ] || return 0
  for current in confin.manifest confout.manifest; do
    [ -e "$current" ] || continue
    while read -r folder id gen suffix; do keep="$keep $(sets_file confout "$folder" "$id" "$gen" "$suffix") "; done < <(sets_lines "$current")
  done
  while read -r folder id gen suffix; do
    file=$(sets_file confout "$folder" "$id" "$gen" "$suffix")
    case "$keep" in *" $file "*) ;; *) rm -f "$file" || sets_fail "cannot remove $file" ;; esac
  done < <(sets_lines confout.manifest.previous)
  rm -f confout.manifest.previous || sets_fail "cannot remove confout.manifest.previous"
}

legacy_to_in() {   # plain output replaces a version 2 input
  local folder file
  if [ -e confin.manifest ]; then mv confin.manifest confin.manifest.old || sets_fail "cannot rename confin.manifest"; fi
  for folder in "${folders[@]}"; do
    for file in "$folder"/confout_+([0-9]) "$folder"/confout_+([0-9]).h5; do
      if [ -e "$file" ]; then mv "$file" "${file/confout_/confin_}" || sets_fail "cannot move $file"; fi
    done
  done
}

# <folders...>: returns 1 if no version 2 set is involved, so that the plain renaming applies.
restart_sets() {
  local folder file plain=0 input=0 text hdf both="" unfinished="" direction=""
  folders=("$@")
  for folder in "${folders[@]}"; do
    text=0; hdf=0
    for file in "$folder"/confout_+([0-9]); do [ -e "$file" ] && text=1; done
    for file in "$folder"/confout_+([0-9]).h5; do [ -e "$file" ] && hdf=1; done
    [ "$text$hdf" != 00 ] && plain=1
    [ "$text$hdf" = 11 ] && both="$folder"
    for file in "$folder"/confout_+([0-9]).g+([0-9]) "$folder"/confout_+([0-9]).g+([0-9]).h5; do [ -e "$file" ] && unfinished="$file"; done
    for file in "$folder"/confin_+([0-9]) "$folder"/confin_+([0-9]).h5; do [ -e "$file" ] && input=1; done
  done
  [ -e confin.manifest ] && input=1
  if [ -e out_to_in.pending ]; then
    read -r direction < out_to_in.pending
    if [ -z "$direction" ]; then direction=legacy; [ -e confout.manifest ] && direction=v2; fi
  elif [ -e confout.manifest ]; then
    [ "$plain" = 1 ] && sets_fail "both confout.manifest and plain confout files are present. Please remove one of them."
    direction=v2
  else
    if [ -n "$unfinished" ]; then
      # Without any input ALF would start afresh without a word.
      if [ "$plain" = 1 ] || [ "$input" = 0 ]; then
        sets_fail "$unfinished belongs to an unfinished set (no confout.manifest). Remove the confout_*.g* files to go on."
      fi
      echo "out_to_in: $unfinished belongs to an unfinished set (no confout.manifest); nothing is changed."
      return 0
    fi
    [ -e confin.manifest ] || return 1
    [ "$plain" = 1 ] || return 0
    direction=legacy
  fi
  [ "$direction" = legacy ] && [ -n "$both" ] && sets_fail "Both plain text and HDF5 configuration present in $both. Please remove one of them."
  # Checked here: a failure inside the loops' input could not stop the script.
  for file in confout.manifest confout.manifest.previous confin.manifest confin.manifest.old; do
    [ ! -e "$file" ] || [ "$(tail -n 1 "$file")" = end ] || sets_fail "$file is incomplete"
  done
  echo "$direction" > out_to_in.pending || sets_fail "cannot write out_to_in.pending"
  case "$direction" in
    v2) sets_to_in ;;
    legacy) legacy_to_in ;;
    *) sets_fail "out_to_in.pending is damaged" ;;
  esac
  sets_drop_old
  sets_drop_previous
  rm -f out_to_in.pending || sets_fail "cannot remove out_to_in.pending"
}
# <<< restart sets

restart_sets . Temp_* && exit 0

for i in Temp_*; do
  (cd "$i" && out_to_in)
done
