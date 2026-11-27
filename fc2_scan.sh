#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S fc2 row 47 start" > fc2.log
rm -rf test_fc2_r47
for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 2000 -m 2000 -k 50 -gdm2 80 -gamp 60 \
  -toyclip 0 -t14max 0.9963 -t24max 0.955 -fc 2 -row 47 -o test_fc2_r47 > /dev/null 2>&1 & done
wait
date "+%H:%M:%S fc2 row 47 done" >> fc2.log
rm -rf test_fc2_r61
for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 2000 -m 2000 -k 50 -gdm2 80 -gamp 60 \
  -toyclip 0 -t14max 0.9963 -t24max 0.955 -fc 2 -row 61 -o test_fc2_r61 > /dev/null 2>&1 & done
wait
date "+%H:%M:%S FC2 COMPLETE" >> fc2.log
