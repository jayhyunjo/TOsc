#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
for ROW in 39 61; do
  rm -rf test_pct_row$ROW
  for j in $(seq 0 18); do
    setsid nohup ./scan_3p1_exact -j $j -n 19 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 \
        -toyclip 1 -row $ROW -gampjob 1 -o test_pct_row$ROW < /dev/null > /dev/null 2>&1 &
  done
  wait
done
echo PCT2 DONE
