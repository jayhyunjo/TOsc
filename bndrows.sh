#!/bin/bash
# Toy-level confirmation of the lattice-bound fix, flip recipe, rows across the
# dip (50/51/52) plus controls at 47 (should not move) and 61.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S bndrows start" > bndrows.log
for R in 50 51 52 47 61; do
  rm -rf test_bnd_r$R
  for j in 0 1 2 3; do ./scan_3p1_exact -j $j -n 4 -t 10000 -m 2000 -k 50 -gdm2 80 -gamp 60 \
      -toyclip 0 -t14max 0.9963 -t24max 0.955 -row $R -o test_bnd_r$R > /dev/null 2>&1 & done
  wait
  date "+%H:%M:%S bnd row $R done" >> bndrows.log
done
date "+%H:%M:%S BNDROWS COMPLETE" >> bndrows.log
