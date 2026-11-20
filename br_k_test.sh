#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
for ROW in 47 61; do
  rm -rf test_br1k400_r${ROW}
  for j in 0 1 2; do
    ./scan_3p1_exact -j $j -n 3 -t 10000 -m 1000 -k 400 -gdm2 80 -gamp 60 \
        -toyclip 1 -branch 1 -row $ROW -o test_br1k400_r${ROW} > /dev/null 2>&1 &
  done
  wait
  echo "row $ROW br1 k400 done" >> brk.log
done
echo "BRK DONE" >> brk.log
