#!/bin/bash
# Toy-free convention scan. The discrepancy is already present with no toys, so
# the family restriction can be identified at ~5 min per point instead of hours.
#   A: t24 capped at the official grid bound 0.955, both t14 branches
#   B: t24 capped at 0.955, lower t14 branch only
#   C: lower t14 branch only, t24 free to 1
#   D: upper t14 branch only (diagnostic: where does the min escape to)
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
rm -f cv_*.txt
date "+%H:%M:%S conv scan start" > conv.log
for CFG in "A -tmax 0.955" "B -tmax 0.955 -branch 1"; do
  set -- $CFG; TAG=$1; shift
  for D in 0.6 2.37 4.0 10.0 30.0; do
    ( ./asimov_curve -dm2 $D "$@" 2>/dev/null | grep RESULT > cv_${TAG}_${D}.txt ) &
  done
done
wait
date "+%H:%M:%S batch 1 (A,B) done" >> conv.log
for CFG in "C -branch 1" "D -branch 2"; do
  set -- $CFG; TAG=$1; shift
  for D in 0.6 2.37 4.0 10.0 30.0; do
    ( ./asimov_curve -dm2 $D "$@" 2>/dev/null | grep RESULT > cv_${TAG}_${D}.txt ) &
  done
done
wait
date "+%H:%M:%S CONV SCAN COMPLETE" >> conv.log
