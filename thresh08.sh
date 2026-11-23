#!/bin/bash
# Oldest-vintage recipe: flip only pred<0.8 bins, re-throw otherwise.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S thresh08 start" > thresh08.log
for R in 30 36 47 61; do
  rm -rf test_t08_r$R
  for j in 0 1 2 3 4; do ./scan_3p1_exact -j $j -n 5 -t 10000 -m 2000 -k 50 -gdm2 80 -gamp 60 -toyclip 0 -toythresh 0.8 -row $R -o test_t08_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S THRESH08 COMPLETE" >> thresh08.log
