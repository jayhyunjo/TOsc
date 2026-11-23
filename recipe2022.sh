#!/bin/bash
# Production-era toy recipe (flip pred<2 bins, re-throw universes with other
# negative bins, then Poisson) = -toyclip 0. Rows 30 (control) / 47 / 61.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S recipe2022 start" > recipe2022.log
for R in 30 47 61; do
  rm -rf test_flip_r$R
  for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 10000 -m 2000 -k 50 -gdm2 80 -gamp 60 -toyclip 0 -row $R -o test_flip_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S RECIPE2022 COMPLETE" >> recipe2022.log
