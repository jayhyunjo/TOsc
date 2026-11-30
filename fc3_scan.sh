#!/bin/bash
# fc2 + LOCAL-fit selection emulation (fcsel 1), physical bounds only
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S fc3 start" > fc3.log
for R in 47 51 61; do
  rm -rf test_fc3_r$R
  for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 2000 -m 2000 -k 50 -gdm2 80 -gamp 60 \
    -toyclip 0 -fc 2 -fcsel 1 -row $R -o test_fc3_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S FC3 ROWS COMPLETE" >> fc3.log
