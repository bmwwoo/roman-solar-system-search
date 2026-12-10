#!/bin/bash
# usage: rungroup.sh groupsfile groupname [outdir]
line=$(grep "^$2 " "$1") || { echo "no group $2"; exit 1; }
set -- $line "${3:-data/trawl}"
name=$1; out="${@: -1}"; roots=("${@:2:$#-2}")
exec ./py code/trawl.py "$name" "$out" "${roots[@]}"
