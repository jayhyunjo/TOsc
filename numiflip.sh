#!/bin/bash
# NuMI-only rows with the production-era toy recipe (flip+rethrow) in the
# weak window 4-21 eV2 plus one good row (47) as control.
# Caveat: in -sub 2 mode the negative-bin rejection still acts on the full
# 364-bin universe, whereas a native NuMI-only production would reject on 182
# bins; if the strip largely closes, recipe vintage is implicated.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S numiflip start" > numiflip.log
for R in 47 52 56 61 66; do
  rm -rf test_numiflip_r$R
  for j in 0 1 2 3; do ./scan_3p1_exact -j $j -n 4 -t 10000 -m 100 -k 50 -gdm2 80 -gamp 60 -toyclip 0 -sub 2 -row $R -o test_numiflip_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S NUMIFLIP COMPLETE" >> numiflip.log
