#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S smdata scan start" > smdata.log
for R in 30 47 61; do
  rm -rf test_smdata_r$R
  for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 10000 -m 2000 -k 50 -gdm2 80 -gamp 60 -toyclip 1 -smdata 1 -row $R -o test_smdata_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S SMDATA SCAN COMPLETE" >> smdata.log
