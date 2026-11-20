#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
for ROW in 47 61; do
  for BR in 1; do
    rm -rf test_br${BR}_r${ROW}
    for j in 0 1 2; do
      ./scan_3p1_exact -j $j -n 3 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 \
          -toyclip 1 -branch $BR -row $ROW -o test_br${BR}_r${ROW} > /dev/null 2>&1 &
    done
    wait
    echo "row $ROW branch $BR done" >> branchtest.log
  done
done
echo "BRANCHTEST DONE" >> branchtest.log
