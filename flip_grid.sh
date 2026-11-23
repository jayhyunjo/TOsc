#!/bin/bash
# Full production-recipe grid: identical to final2 except -toyclip 0
# (flip pred<2 + re-throw = the ec53810 vintage implicated by the plateau and
# NuMI-only closures). Output: output_3p1_flipgrid / contour_3p1_flipgrid.root
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
rm -rf output_3p1_flipgrid logs_flipgrid; mkdir -p logs_flipgrid
date "+FLIPGRID START %H:%M %Z" > flipgrid.log
for j in $(seq 0 18); do
  ./scan_3p1_exact -j $j -n 19 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 \
      -toyclip 0 -o output_3p1_flipgrid > logs_flipgrid/job_$j.log 2>&1 &
done
wait
date "+FLIPGRID SCAN DONE %H:%M %Z" >> flipgrid.log
/home/jjo/root-build/bin/root -l -b -q 'plot_3p1_exact.C("output_3p1_flipgrid", 80, 60)' > extract_flipgrid.txt 2>&1
mv contour_3p1_exact.root contour_3p1_flipgrid.root 2>/dev/null
mv contour_3p1_exact.png  contour_3p1_flipgrid.png  2>/dev/null
date "+FLIPGRID COMPLETE %H:%M %Z" >> flipgrid.log
