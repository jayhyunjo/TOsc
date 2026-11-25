#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
rm -f alt_*.txt
date "+%H:%M:%S altplane scan start" > alt.log
for D in 1.059 2.113 2.371 2.661 2.985 4.217 11.885; do
  ( ./asimov_altplane -dm2 $D -sel 1 -tmax 0.955 -t14max 0.9963 -t14min 1e-4 2>/dev/null | grep RESULT > alt_$D.txt ) &
done
wait
date "+%H:%M:%S ALTPLANE COMPLETE" >> alt.log
