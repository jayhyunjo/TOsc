#!/bin/bash
# Fine toy-free ladder across the dip: does the Asimov separation itself peak
# at 3.76 (our toy result) or at 2.66 (published)?
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
rm -f dp_*.txt
date "+%H:%M:%S dipscan start" > dipscan.log
for D in 1.679 1.884 2.113 2.371 2.661 2.985 3.350 3.758 4.217 4.732 5.309; do
  ( ./asimov_curve -dm2 $D -sel 1 2>/dev/null | grep RESULT > dp_$D.txt ) &
done
wait
date "+%H:%M:%S DIPSCAN COMPLETE" >> dipscan.log
