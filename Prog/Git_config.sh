#!/bin/sh
# Git_config.sh [folder]: writes git.h and git_status.h into folder (default: the current folder; the Makefile: build/gen)
out="${1:-.}"
if git status  > /dev/null 2>&1
then 
  echo "#define GIT" > "$out/git.h"
  if [ -n "$(git status --porcelain --untracked-files=no)" ]; then
    echo "#define GIT_COMMIT_HASH \"$(git log -1 --format=%h)-dirty\"" >> "$out/git.h"
  else
    echo "#define GIT_COMMIT_HASH \"$(git log -1 --format=%h)\"" >> "$out/git.h"
  fi
  echo "#define GIT_BRANCH \"$(git rev-parse --abbrev-ref HEAD)\"" >> "$out/git.h"
  # year of the last commit, for the copyright line of the start-up text (always current, same commit = same year)
  echo "#define ALF_YEAR \"$(git log -1 --format=%cd --date=format:%Y)\"" >> "$out/git.h"
  git status | sed 's|"|""|g' | sed 's|^|write(50,*) "|' | sed 's|$|"|' > "$out/git_status.h"
else
  echo "#define ALF_YEAR \"$(date +%Y)\"" > "$out/git.h"
  echo "" > "$out/git_status.h"
fi
