#!/bin/bash
# usage: stack_run.sh det [det ...]  -- prep + search (+control for a few) for each detector, deleting the S/N cube afterwards
sd=data/K/stack
for det in "$@"; do
  d2=$(printf %02d $det)
  [ -f $sd/peaks_det$d2.csv ] && grep -q SEARCHDONE logs/search_det$d2.log 2>/dev/null && [ ! -f $sd/Z_det$d2.npy ] && continue
  ./py code/stack_prep.py data/K/exptable.csv $det $sd > logs/prep_det$d2.log 2>&1 || { echo "prep failed $det"; rm -f $sd/Z_det$d2.npy; continue; }
  ./py code/stack_search.py $sd $det > logs/search_det$d2.log 2>&1 || echo "search failed $det"
  case " 3 8 12 16 " in *" $det "*) ./py code/stack_search.py $sd $det 1 > logs/search_det${d2}_ctl.log 2>&1;; esac
  rm -f $sd/Z_det$d2.npy
  echo "STACKDONE $det"
done
