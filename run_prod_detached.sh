#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
rm -rf output_3p1_prod logs_3p1_prod
mkdir -p logs_3p1_prod
for j in $(seq 0 18); do
  setsid nohup ./scan_3p1_exact -j $j -n 19 -t 10000 -m 1000 -k 50 -gdm2 60 -gamp 60 \
      -toyclip 1 -o output_3p1_prod > logs_3p1_prod/job_$j.log 2>&1 &
done
disown -a
echo "launched detached: $(pgrep -c -f 'scan_3p1_exact [-]j') jobs"
