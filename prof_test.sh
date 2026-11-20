#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
for K in 50 400; do
  rm -rf test_k${K}_r61
  for j in 0 1 2; do
    ./scan_3p1_exact -j $j -n 3 -t 10000 -m 1000 -k $K -gdm2 80 -gamp 60 \
        -toyclip 1 -row 61 -o test_k${K}_r61 > /dev/null 2>&1 &
  done
  wait
  echo "k=$K done" >> proftest.log
done
echo "PROFTEST DONE" >> proftest.log
