#!/bin/bash
# deep, slow-mover pass: fainter limit, only rates < 1.1"/hr (objects beyond ~100 AU)
P=${1:-2}
for f in data/trawl/*_slowbright.csv; do
  g=$(basename "$f" _slowbright.csv)
  grep -q "^DONE" "logs/$g.log" 2>/dev/null || continue
  grep -q "^VETDONE" "logs/vetdeep_$g.log" 2>/dev/null && continue
  echo "$g"
done | xargs -P "$P" -I{} sh -c 'MAGLIM=26.3 RATEMAX=1.1 SUFFIX=_deep ./py code/vet.py {} > logs/vetdeep_{}.log 2>&1'
echo VETDEEPDONE
