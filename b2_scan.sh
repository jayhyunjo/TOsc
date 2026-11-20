#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
rm -f s2_*.txt
for D in 0.335 0.668 1.059 2.371 4.217 11.885 42.17; do
  ( ./asimov_curve -dm2 $D -sel 1 2>/dev/null | grep RESULT > s2_$D.txt ) &
done
wait
date "+%H:%M:%S 2SIGMA SCAN COMPLETE" > s2.log
