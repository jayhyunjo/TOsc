#!/bin/bash
# Does the ee plane use the FIXED data-profiled hypothesis (no per-toy FC)?
# That construction is systematically weaker, which is the direction needed.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S ee fc0 start" > ee6.log
rm -rf test_eeF0_r47
for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 \
  -toyclip 0 -plane 1 -row 47 -o test_eeF0_r47 > /dev/null 2>&1 & done
wait
date "+%H:%M:%S EE FC0 COMPLETE" >> ee6.log
