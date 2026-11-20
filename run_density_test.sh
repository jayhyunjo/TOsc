#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
rm -rf test_k400 logs_k400; mkdir -p logs_k400
for ROW in 33 34 35 36 37 52; do
  for j in $(seq 0 18); do
    setsid nohup ./scan_3p1_exact -j $j -n 19 -t 10000 -m 50 -k 400 -gdm2 60 -gamp 60 \
        -toyclip 1 -row $ROW -o test_k400 > logs_k400/job_${ROW}_$j.log 2>&1 &
  done
  wait
done
echo DENSITY TEST DONE
