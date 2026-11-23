#!/bin/bash
# Overnight 2026-11-23: after flipgrid completes:
#  1. full-curve comparison + verdict plots under the production recipe
#  2. fragmentation/drop-rate measurement on the flipgrid per-toy contours
#  3. high-stat (4000 SM) flip rows at 47/61 for the kink core at ~1%
#  4. NuMI-only flip rows 30/36/40/72 to complete that curve
#  5. summary -> flip_summary.txt
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
LOG=overnight3.log
ROOT=/home/jjo/root-build/bin/root
note(){ date "+%H:%M:%S $1" >> $LOG; }
note "overnight3 armed"
until grep -q "FLIPGRID COMPLETE" flipgrid.log; do sleep 120; done
note "flipgrid done"

$ROOT -l -b -q flipgrid_compare.C > flip_compare.txt 2>&1
$ROOT -l -b -q vplots_flip.C >> $LOG 2>&1
$ROOT -l -b -q 'quantile_diag.C("output_3p1_flipgrid",80,60)' > qdiag_flip.txt 2>&1
note "stage1-2 compare, plots, fragmentation done"

for R in 47 61; do
  rm -rf test_fliphi_r$R
  for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 10000 -m 4000 -k 50 -gdm2 80 -gamp 60 -toyclip 0 -row $R -o test_fliphi_r$R > /dev/null 2>&1 & done
  wait
  note "fliphi row $R done"
done

for R in 30 36 40 72; do
  rm -rf test_numiflip_r$R
  for j in 0 1 2 3; do ./scan_3p1_exact -j $j -n 4 -t 10000 -m 100 -k 50 -gdm2 80 -gamp 60 -toyclip 0 -sub 2 -row $R -o test_numiflip_r$R > /dev/null 2>&1 & done
done
wait
note "numi flip extension done"

{ echo "==================== FLIP SUMMARY $(date '+%F %H:%M %Z')"
  echo; echo "--- full-curve ratios (production recipe):"; cat flip_compare.txt | grep -A20 "FLIPGRID"
  echo; echo "--- fragmentation at rows (production recipe):"; grep -E "NO contour|row|dm2" qdiag_flip.txt | head -14
} > flip_summary.txt 2>&1
note "OVERNIGHT3 COMPLETE"
