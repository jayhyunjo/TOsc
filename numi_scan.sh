#!/bin/bash
# 1) regression: default mode after the -sub patch must reproduce final2
# 2) NuMI-only rows for comparison against the published NuMI-only exclusion
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S numi queue start" > numi.log
rm -rf test_regress_r40 test_numi_r40 test_numi_r47 test_numi_r61
for j in 0 1 2; do ./scan_3p1_exact -j $j -n 3 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 -toyclip 1 -row 40 -o test_regress_r40 > /dev/null 2>&1 & done
for R in 40 47 61; do
  for j in 0 1 2; do ./scan_3p1_exact -j $j -n 3 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 -toyclip 1 -sub 2 -row $R -o test_numi_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S NUMI QUEUE COMPLETE" >> numi.log
