#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
rm -rf output_3p1_certified logs_3p1_certified; mkdir -p logs_3p1_certified
date "+CERTIFIED RUN START %H:%M %Z" > certified_run.log
for j in $(seq 0 18); do
  setsid nohup ./scan_3p1_exact -j $j -n 19 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 \
      -toyclip 1 -o output_3p1_certified > logs_3p1_certified/job_$j.log 2>&1 &
done
wait
date "+CERTIFIED RUN DONE %H:%M %Z" >> certified_run.log
/home/jjo/root-build/bin/root -l -b -q 'plot_3p1_exact.C("output_3p1_certified", 80, 60)' > extract_certified.txt 2>&1
mv contour_3p1_exact.root contour_3p1_certified.root 2>/dev/null
mv contour_3p1_exact.png  contour_3p1_certified.png  2>/dev/null
date "+CERTIFIED EXTRACTION DONE %H:%M %Z" >> certified_run.log
