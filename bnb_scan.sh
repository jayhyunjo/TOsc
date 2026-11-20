#!/bin/bash
# BNB-only Asimov curve: the appearance sensitivity is BNB-dominated, but the
# chi2 certification against the official map covered the NuMI subset only.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
rm -f bn_*.txt
date "+%H:%M:%S bnb scan start" > bnb.log
for D in 0.6 1.0 2.37 4.0 10.0 30.0; do
  ( ./asimov_curve -dm2 $D -sub 1 2>/dev/null | grep RESULT > bn_$D.txt ) &
done
wait
date "+%H:%M:%S BNB SCAN COMPLETE" >> bnb.log
