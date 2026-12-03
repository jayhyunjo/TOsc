#!/bin/bash
# Key localization test: CLs with the 3nu Asimov as the dataset, ee plane.
# If this matches published gh_asimov (graph_95_00002), the chi2+profiling are
# right in this plane and the 4-5% median offset is purely toy-ensemble.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
date "+%H:%M:%S ee asimov start" > ee5.log
for R in 47 61; do
  rm -rf test_eeA_r$R
  for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 10000 -m 100 -k 50 -gdm2 80 -gamp 60 \
    -toyclip 0 -fc 2 -fcsel 3 -plane 1 -asimovdata 1 -row $R -o test_eeA_r$R > /dev/null 2>&1 & done
done
wait
date "+%H:%M:%S EE ASIMOV COMPLETE" >> ee5.log
