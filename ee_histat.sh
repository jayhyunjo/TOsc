#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S ee histat start" > ee2.log
for R in 47 61; do
  rm -rf test_eeH_r$R
  for j in $(seq 0 8); do ./scan_3p1_exact -j $j -n 9 -t 10000 -m 2000 -k 50 -gdm2 80 -gamp 60 \
    -toyclip 0 -fc 2 -fcsel 3 -plane 1 -row $R -o test_eeH_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S EE HISTAT COMPLETE" >> ee2.log
