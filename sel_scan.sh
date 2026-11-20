#!/bin/bash
# Paper rule (Methods, line 2140): at each point in the 2D plane the third
# parameter is the one that minimises chi2 with respect to the DATA. Evaluate
# the Asimov separation at that member, toy-free.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
rm -f sl_*.txt
date "+%H:%M:%S sel scan start" > sel.log
for D in 0.6 1.0 1.5 2.37 4.0 10.0 30.0 80.0; do
  ( ./asimov_curve -dm2 $D -sel 1 2>/dev/null | grep RESULT > sl_$D.txt ) &
done
wait
date "+%H:%M:%S SEL SCAN COMPLETE" >> sel.log
