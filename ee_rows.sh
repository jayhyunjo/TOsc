#!/bin/bash
# Phase 3 validation: nue-disappearance plane, fcsel 3 construction
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S ee rows start" > ee.log
for R in 40 47; do
  rm -rf test_ee_r$R
  for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 2000 -m 2000 -k 50 -gdm2 80 -gamp 60 \
    -toyclip 0 -fc 2 -fcsel 3 -plane 1 -row $R -o test_ee_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S ee rows 40/47 done" >> ee.log
for R in 52 61; do
  rm -rf test_ee_r$R
  for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 2000 -m 2000 -k 50 -gdm2 80 -gamp 60 \
    -toyclip 0 -fc 2 -fcsel 3 -plane 1 -row $R -o test_ee_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S EE ROWS COMPLETE" >> ee.log
