#!/bin/bash
# fc2 with PHYSICAL bounds only (no lattice caps): candidate exact production config
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S fc2nb start" > fc2nb.log
for R in 47 51 61; do
  rm -rf test_fc2nb_r$R
  for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 2000 -m 2000 -k 50 -gdm2 80 -gamp 60 \
    -toyclip 0 -fc 2 -row $R -o test_fc2nb_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S FC2NB COMPLETE" >> fc2nb.log
