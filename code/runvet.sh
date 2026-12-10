#!/bin/bash
# usage: runvet.sh [parallel] -- vet every trawled group lacking a VETDONE log
P=${1:-2}
for f in data/trawl/*_slowbright.csv; do
  g=$(basename "$f" _slowbright.csv)
  grep -q "^DONE" "logs/$g.log" 2>/dev/null || continue
  grep -q "^VETDONE" "logs/vet_$g.log" 2>/dev/null && continue
  echo "$g"
done | xargs -P "$P" -I{} sh -c './py code/vet.py {} > logs/vet_{}.log 2>&1'
echo VETALLDONE
