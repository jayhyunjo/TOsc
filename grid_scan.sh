#!/bin/bash
# Apply the OFFICIAL lattice bounds: t14 in [1e-4, 0.9963] (4000 log steps) and
# t24 <= 0.955 (100 log steps). Family members outside these were unreachable
# in production, and config D showed our profiled minimum sits exactly on the
# upper-t14 branch that the t14 bound truncates.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
rm -f gr_*.txt
date "+%H:%M:%S grid-bounds scan start" > grid.log
for D in 0.6 1.0 1.5 2.37 4.0 10.0 30.0 80.0; do
  ( ./asimov_curve -dm2 $D -sel 1 -t14max 0.9963 -t14min 1e-4 -tmax 0.955 2>/dev/null | grep RESULT > gr_$D.txt ) &
done
wait
date "+%H:%M:%S GRID SCAN COMPLETE" >> grid.log
