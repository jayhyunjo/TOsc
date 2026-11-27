#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S fc1 scan start" > fc1.log
for R in 47 61; do
  rm -rf test_fc1_r$R
  for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 10000 -m 2000 -k 50 -gdm2 80 -gamp 60 \
    -toyclip 0 -t14max 0.9963 -t24max 0.955 -fc 1 -row $R -o test_fc1_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S FC1 COMPLETE" >> fc1.log
