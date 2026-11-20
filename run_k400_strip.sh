#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
while pgrep -f "scan_3p1_exact [-]j" > /dev/null; do sleep 120; done
sleep 20
date "+K400 STRIP START %H:%M %Z"
for ROW in 33 34 35 36 37; do
  rm -rf test_k400_row$ROW
  for j in $(seq 0 18); do
    setsid nohup ./scan_3p1_exact -j $j -n 19 -t 10000 -m 50 -k 400 -gdm2 60 -gamp 60 \
        -toyclip 1 -row $ROW -o test_k400_row$ROW > /dev/null 2>&1 &
  done
  wait
  echo "k400 row $ROW done"
done
date "+K400 STRIP DONE %H:%M %Z"
