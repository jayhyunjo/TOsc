#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
for ROW in 47 61; do
  rm -rf test_fcbr_r${ROW}
  for j in 0 1 2; do
    ./scan_3p1_exact -j $j -n 3 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 \
        -toyclip 1 -branch 1 -fc 1 -row $ROW -o test_fcbr_r${ROW} > /dev/null 2>&1 &
  done
  wait
  echo "row $ROW fc+branch done" >> fcbr.log
done
echo "FCBR DONE" >> fcbr.log
