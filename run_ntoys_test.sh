#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
for CFG in "1000 t1k" "2000 t2k"; do
  set -- $CFG
  NT=$1; TAG=$2
  for ROW in 35 52; do
    rm -rf test_${TAG}_row$ROW
    for j in $(seq 0 18); do
      ./scan_3p1_exact -j $j -n 19 -t $NT -m 500 -k 50 -gdm2 60 -gamp 60 \
          -row $ROW -o test_${TAG}_row$ROW > /dev/null 2>&1 &
    done
    wait
    echo "$TAG row $ROW done"
  done
done
date "+NTOYS TEST DONE %H:%M %Z"
