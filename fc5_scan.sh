#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S fc5 start" > fc5.log
for R in 47 51 61; do
  rm -rf test_fc5_r$R
  for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 2000 -m 2000 -k 50 -gdm2 80 -gamp 60 \
    -toyclip 0 -fc 2 -fcsel 3 -row $R -o test_fc5_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S FC5 ROWS COMPLETE" >> fc5.log
