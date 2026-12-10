#!/bin/bash
# usage: runall.sh groupsfile [parallel]  -- run trawl for every group not yet done
gf=$1; P=${2:-2}
cut -d' ' -f1 "$gf" | while read g; do
  [ -f "data/trawl/${g}_slowbright.csv" ] && grep -q "^DONE" "logs/$g.log" 2>/dev/null && continue
  echo "$g"
done | xargs -P "$P" -I{} sh -c './code/rungroup.sh '"$gf"' {} > logs/{}.log 2>&1'
echo ALLDONE
