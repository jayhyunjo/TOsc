#!/bin/bash
# Last two untested knobs, rows 47/61:
#  crn:  common random numbers for the per-point 4nu ensembles (if production
#        re-seeded each grid-point job identically, their per-toy CLs surfaces
#        were smooth; affects per-toy contour behaviour)
#  t7k:  7000 pdf toys (the count the user remembers) -> noisier per-point
#        p-values -> more per-toy contour fragmentation
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S lastknobs start" > lastknobs.log
for R in 47 61; do
  rm -rf test_crn_r$R
  for j in 0 1 2 3 4; do ./scan_3p1_exact -j $j -n 5 -t 10000 -m 2000 -k 50 -gdm2 80 -gamp 60 -toyclip 1 -crn 1 -row $R -o test_crn_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S crn rows done" >> lastknobs.log
for R in 47 61; do
  rm -rf test_t7k_r$R
  for j in 0 1 2 3 4; do ./scan_3p1_exact -j $j -n 5 -t 7000 -m 2000 -k 50 -gdm2 80 -gamp 60 -toyclip 1 -row $R -o test_t7k_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S LASTKNOBS COMPLETE" >> lastknobs.log
