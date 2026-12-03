#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S ee pitch test start" > ee4.log
for R in 47 61; do
  rm -rf test_eeP_r$R
  for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 2000 -m 2000 -k 50 -gdm2 80 -gamp 60 \
    -toyclip 0 -fc 2 -fcsel 3 -plane 1 -amplo -2.0 -row $R -o test_eeP_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S EE PITCH COMPLETE" >> ee4.log
