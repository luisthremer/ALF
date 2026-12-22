#!/bin/bash
if [ -z "$BASH_VERSION" ]; then
  >&2 echo "out_to_in: run this script with bash"
  exit 1
fi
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
# No complete set is removed: the replaced one is set aside as replaced.confin.manifest and replaced.confin_*.
# The set aside before that one is removed by the next replacement.
sets_fail() { >&2 echo "out_to_in: $*"; exit 1; }

sets_lines() {   # <manifest>: "folder id generation suffix" per owner
  awk '$1 == "owner" { print $5, $3, $4, $6 }' "$1"
}

sets_file() {    # <confin|confout> <folder> <id> <generation> <suffix>
  local name="$2/$1_$3.g$4"
  [ "$5" = h5 ] && name="$name.h5"
  echo "$name"
}

sets_prefixed() {   # <prefix> <file>: the file's name with the prefix
  case "$2" in */*) echo "${2%/*}/$1${2##*/}" ;; *) echo "$1$2" ;; esac
}

sets_aside() { sets_prefixed replaced. "$1"; }   # <file>: its name once set aside

sets_named() {   # <manifest>: the input files it names that are there
  local folder id gen suffix file
  while read -r folder id gen suffix; do
    file=$(sets_file confin "$folder" "$id" "$gen" "$suffix")
    [ ! -e "$file" ] || echo "$file"
  done <<SETS_END
$(sets_lines "$1")
SETS_END
}

sets_plain() {   # <confin|confout>: the plain files of all folders
  local folder file
  for folder in "${folders[@]}"; do
    for file in "$folder"/"$1"_+([0-9]) "$folder"/"$1"_+([0-9]).h5; do [ ! -e "$file" ] || echo "$file"; done
  done
}

sets_moves() {   # <files...>: print the commands that move them out of the way without overwriting a file
  local file n="" taken=1
  while [ "$taken" = 1 ]; do
    taken=0
    for file in "$@"; do [ ! -e "$(sets_prefixed "unused$n." "$file")" ] || taken=1; done
    [ "$taken" = 0 ] || n=$((n+1))
  done
  for file in "$@"; do echo "  mv $file $(sets_prefixed "unused$n." "$file")"; done
}

# The set that is to replace the input is complete. <direction> <pending: 0 or 1>
sets_check() {
  local folder id gen suffix file manifest missing="" stale=""
  if [ "$1" = v2 ]; then
    [ -e confout.manifest ] || return 0      # already moved
    while read -r folder id gen suffix; do
      file=$(sets_file confout "$folder" "$id" "$gen" "$suffix")
      [ -e "$file" ] || { [ "$2" = 1 ] && [ -e "$(sets_file confin "$folder" "$id" "$gen" "$suffix")" ]; } \
        || missing="$missing $file"
    done <<SETS_END
$(sets_lines confout.manifest)
SETS_END
    [ -z "$missing" ] || sets_fail "the new set is not complete, missing:$missing. Nothing is changed."
    return 0
  fi
  manifest=confin.manifest
  [ -e "$manifest" ] || manifest=confin.manifest.old
  [ -e "$manifest" ] || return 0
  while read -r folder id gen suffix; do
    if [ -e "$folder/confout_$id" ] || [ -e "$folder/confout_$id.h5" ]; then
      :
    elif [ "$2" = 0 ] || { [ ! -e "$folder/confin_$id" ] && [ ! -e "$folder/confin_$id.h5" ]; }; then
      missing="$missing $folder/confout_$id"
    fi
    if [ "$2" = 0 ]; then
      for file in "$folder/confin_$id" "$folder/confin_$id.h5"; do [ ! -e "$file" ] || stale="$stale $file"; done
    fi
  done <<SETS_END
$(sets_lines "$manifest")
SETS_END
  [ -z "$missing" ] || sets_fail "the plain output does not replace every owner of $manifest, missing:$missing. Nothing is changed."
  [ -z "$stale" ] || sets_fail "both $manifest and plain input files are present:$stale. Nothing is changed."
  # ALF leaves confin.manifest.imported when it imports from the set; it refuses to do so beside plain output.
  if [ "$2" != 1 ] && ! cmp -s confin.manifest confin.manifest.imported; then
    {
      echo "out_to_in: plain confout files stand beside the restart set confin.manifest and no import from this set" \
        "wrote them, so they may be older than the set. Nothing is changed."
      echo "To continue from the set, move the plain files away:"
      sets_moves $(sets_plain confout)
      echo "To continue from them instead, move the set away and run this script again:"
      sets_moves "$manifest" $(sets_named "$manifest")
      printf '  bash %q\n' "$0"
    } >&2
    exit 1
  fi
}

# The commands that make the set just set aside the input again, printed once it is in place.
sets_way_back() {
  local folder id gen suffix file current="" old=""
  while read -r folder id gen suffix; do
    file=$(sets_file confin "$folder" "$id" "$gen" "$suffix")
    [ ! -e "$(sets_aside "$file")" ] || old="$old $file"
  done <<SETS_END
$(sets_lines replaced.confin.manifest)
SETS_END
  if [ -e confin.manifest ]; then
    current=confin.manifest
    # A file both sets name stays where it is.
    for file in $(sets_named confin.manifest); do
      awk '$1 == "owner" { print $5 "/confin_" $3 ".g" $4 ($6 == "h5" ? ".h5" : "") }' replaced.confin.manifest \
        | grep -qxF "$file" || current="$current $file"
    done
  else
    current=$(sets_plain confin)
  fi
  echo "The next replacement removes it. To go back to it instead of the input now in place:"
  sets_moves $current
  echo "  mv replaced.confin.manifest confin.manifest"
  for file in $old; do echo "  mv $(sets_aside "$file") $file"; done
  echo "Measurement files still hold the bins written after that checkpoint. Put back copies from that time or move"
  echo "these files away before the next run, or the same bins are counted twice."
}

sets_to_in() {   # the output is a version 2 set
  local folder id gen suffix from to old
  if [ -e confout.manifest ]; then
    if [ -e confin.manifest ] && [ ! -e confin.manifest.old ]; then
      cp confin.manifest confin.manifest.old.tmp && mv confin.manifest.old.tmp confin.manifest.old || sets_fail "cannot copy confin.manifest"
    fi
    while read -r folder id gen suffix; do
      from=$(sets_file confout "$folder" "$id" "$gen" "$suffix"); to=$(sets_file confin "$folder" "$id" "$gen" "$suffix")
      if [ -e "$from" ]; then mv "$from" "$to" || sets_fail "cannot move $from"; fi
      # A plain input of the same owner is replaced by this set.
      for old in "confin_$id" "confin_$id.h5"; do
        if [ -e "$folder/$old" ]; then mv "$folder/$old" "$folder/replaced.$old" || sets_fail "cannot move $folder/$old"; fi
      done
    done <<SETS_END
$(sets_lines confout.manifest)
SETS_END
    mv confout.manifest confin.manifest || sets_fail "cannot rename confout.manifest"
  fi
}

sets_retire() {   # the new set is in place: set the previous one aside
  local folder id gen suffix file keep=""
  if [ -e confin.manifest.old ]; then
    if [ -e confin.manifest ]; then
      while read -r folder id gen suffix; do keep="$keep $(sets_file confin "$folder" "$id" "$gen" "$suffix") "; done <<SETS_END
$(sets_lines confin.manifest)
SETS_END
    fi
    if [ -e replaced.confin.manifest ]; then
      while read -r folder id gen suffix; do
        file=$(sets_aside "$(sets_file confin "$folder" "$id" "$gen" "$suffix")")
        rm -f "$file" || sets_fail "cannot remove $file"
      done <<SETS_END
$(sets_lines replaced.confin.manifest)
SETS_END
      rm -f replaced.confin.manifest || sets_fail "cannot remove replaced.confin.manifest"
    fi
    while read -r folder id gen suffix; do
      file=$(sets_file confin "$folder" "$id" "$gen" "$suffix")
      case "$keep" in
        *" $file "*) ;;
        *) if [ -e "$file" ]; then mv "$file" "$(sets_aside "$file")" || sets_fail "cannot set $file aside"; fi ;;
      esac
    done <<SETS_END
$(sets_lines confin.manifest.old)
SETS_END
    mv confin.manifest.old replaced.confin.manifest || sets_fail "cannot set confin.manifest.old aside"
    echo "out_to_in: the previous restart set is set aside: replaced.confin.manifest and the replaced.confin_* files."
    sets_way_back
  fi
  rm -f confin.manifest.imported || sets_fail "cannot remove confin.manifest.imported"
}

sets_drop_previous() {   # remove what only confout.manifest.previous names, then that file
  local folder id gen suffix file keep="" current
  [ -e confout.manifest.previous ] || return 0
  for current in confin.manifest confout.manifest; do
    [ -e "$current" ] || continue
    while read -r folder id gen suffix; do keep="$keep $(sets_file confout "$folder" "$id" "$gen" "$suffix") "; done <<SETS_END
$(sets_lines "$current")
SETS_END
  done
  while read -r folder id gen suffix; do
    file=$(sets_file confout "$folder" "$id" "$gen" "$suffix")
    case "$keep" in *" $file "*) ;; *) rm -f "$file" || sets_fail "cannot remove $file" ;; esac
  done <<SETS_END
$(sets_lines confout.manifest.previous)
SETS_END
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

sets_complete_input() {   # confin.manifest names only files that are there
  local folder id gen suffix
  [ -e confin.manifest ] && [ "$(tail -n 1 confin.manifest)" = end ] || return 1
  while read -r folder id gen suffix; do
    [ -e "$(sets_file confin "$folder" "$id" "$gen" "$suffix")" ] || return 1
  done <<SETS_END
$(sets_lines confin.manifest)
SETS_END
}

# <folders...>: returns 1 if no version 2 set is involved, so that the plain renaming applies.
restart_sets() {
  local folder file plain=0 input=0 text hdf both="" unfinished="" direction="" pending=0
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
    pending=1
    read -r direction < out_to_in.pending
    if [ -z "$direction" ]; then
      if [ -e confout.manifest ]; then direction=v2
      elif [ "$plain" = 0 ] && sets_complete_input; then
        rm -f out_to_in.pending || sets_fail "cannot remove out_to_in.pending"
        echo "out_to_in: out_to_in.pending was empty, there is no output and the input set is complete; nothing else is changed."
        return 0
      else
        sets_fail "out_to_in.pending is empty and what was interrupted cannot be told. Nothing is changed. Check the" \
          "confin and confout files, then remove out_to_in.pending."
      fi
    fi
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
  for file in confout.manifest confout.manifest.previous confin.manifest confin.manifest.old replaced.confin.manifest; do
    [ ! -e "$file" ] || [ "$(tail -n 1 "$file")" = end ] || sets_fail "$file is incomplete"
  done
  case "$direction" in v2|legacy) ;; *) sets_fail "out_to_in.pending is damaged" ;; esac
  sets_check "$direction" "$pending"
  echo "$direction" > out_to_in.pending.tmp && mv out_to_in.pending.tmp out_to_in.pending || sets_fail "cannot write out_to_in.pending"
  case "$direction" in
    v2) sets_to_in ;;
    legacy) legacy_to_in ;;
  esac
  sets_retire
  sets_drop_previous
  rm -f out_to_in.pending || sets_fail "cannot remove out_to_in.pending"
}
# <<< restart sets

restart_sets . Temp_* && exit 0

for i in Temp_*; do
  (cd "$i" && out_to_in)
done
