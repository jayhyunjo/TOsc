#!/bin/bash
# Is the narrow dip at 3.758 a t24-lattice artifact? Production profiled over
# 100 t24 x 4000 t14; we use k=50. Re-run the dip region with k=200.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
rm -f kd_*.txt
date "+%H:%M:%S kdense start" > kdense.log
for D in 2.371 2.661 2.985 3.350 3.758 4.217; do
  ( ./asimov_curve -dm2 $D -sel 1 -k 200 2>/dev/null | grep RESULT > kd_$D.txt ) &
done
( ./asimov_curve -dm2 3.758 -sel 1 -dump 1 2>/dev/null | grep LADDER > ladder_3758.txt ) &
( ./asimov_curve -dm2 2.661 -sel 1 -dump 1 2>/dev/null | grep LADDER > ladder_2661.txt ) &
wait
date "+%H:%M:%S KDENSE COMPLETE" >> kdense.log
