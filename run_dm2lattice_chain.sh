#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
while pgrep -f "scan_3p1_exact [-]j" > /dev/null; do sleep 60; done
sleep 20
rm -rf output_3p1_dm80 logs_3p1_dm80; mkdir -p logs_3p1_dm80
date "+DM80 START %H:%M %Z"
for j in $(seq 0 18); do
  setsid nohup ./scan_3p1_exact -j $j -n 19 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 \
      -toyclip 1 -o output_3p1_dm80 > logs_3p1_dm80/job_$j.log 2>&1 &
done
wait
date "+DM80 DONE %H:%M %Z"
