#!/bin/bash
# fcsel 2: data = global fit (physical bounds); toys = local refit seeded at the
# data's fitted member (the total_data_grids catalog pattern)
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S fc4 start" > fc4.log
for R in 47 51 61; do
  rm -rf test_fc4_r$R
  for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 2000 -m 2000 -k 50 -gdm2 80 -gamp 60 \
    -toyclip 0 -fc 2 -fcsel 2 -row $R -o test_fc4_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S FC4 ROWS COMPLETE" >> fc4.log
