#!/bin/bash
# Overnight queue 2026-11-20. Stages, each logged to overnight.log:
#  0. wait for numi_scan.sh (regression row + NuMI-only rows 40/47/61)
#  1. regression check of the patched scanner (must PASS)
#  2. NuMI-only extension rows 30/36/52/56/66/72
#  3. Asimov-as-data CLs rows (tests what published gh_asimov is) 9 rows
#  4. high-statistics SM toys (4000) at rows 47 and 61, default construction
#  5. toy-free appearance curve, paper rule, 40 dm2 values
#  6. toy-free ee-disappearance curve, paper rule, 24 dm2 values
#  7. summaries -> overnight_summary.txt
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
LOG=overnight.log
ROOT=/home/jjo/root-build/bin/root
note(){ date "+%H:%M:%S $1" >> $LOG; }
note "overnight queue armed"

while [ "$(ps -C scan_3p1_exact -o pid= | wc -l)" -gt 0 ]; do sleep 120; done
sleep 10
note "stage0 numi_scan finished"

$ROOT -l -b -q regress_check.C >> $LOG 2>&1
note "stage1 regression checked"

for R in 30 36 52 56 66 72; do
  rm -rf test_numi_r$R
  for j in 0 1 2; do ./scan_3p1_exact -j $j -n 3 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 -toyclip 1 -sub 2 -row $R -o test_numi_r$R > /dev/null 2>&1 & done
done
wait
note "stage2 NuMI-only extension done"

for R in 30 36 40 47 52; do
  rm -rf test_asidata_r$R
  for j in 0 1 2; do ./scan_3p1_exact -j $j -n 3 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 -toyclip 1 -asimovdata 1 -row $R -o test_asidata_r$R > /dev/null 2>&1 & done
done
wait
for R in 56 61 66 72; do
  rm -rf test_asidata_r$R
  for j in 0 1 2; do ./scan_3p1_exact -j $j -n 3 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 -toyclip 1 -asimovdata 1 -row $R -o test_asidata_r$R > /dev/null 2>&1 & done
done
wait
note "stage3 asimov-as-data rows done"

for R in 47 61; do
  rm -rf test_hisigma_r$R
  for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 10000 -m 4000 -k 50 -gdm2 80 -gamp 60 -toyclip 1 -row $R -o test_hisigma_r$R > /dev/null 2>&1 & done
  wait
done
note "stage4 high-stat SM rows done"

rm -f oa_*.txt
for B in 0 1; do
  for D in 0.0133 0.0237 0.0422 0.075 0.133 0.237 0.422 0.75 1.33 2.37; do
    DD=$(python3 -c "print($D*10**$B)")
    ( ./asimov_curve -dm2 $DD -sel 1 2>/dev/null | grep RESULT > oa_$DD.txt ) &
  done
  wait
done
for D in 23.7 42.2 75.0 13.3; do
  ( ./asimov_curve -dm2 $D -sel 1 2>/dev/null | grep RESULT > oa_$D.txt ) &
done
wait
note "stage5 toy-free appearance curve done"

rm -f oe_*.txt
for D in 0.1 0.18 0.32 0.56 0.75 1.0 1.33 1.78 2.37 3.16 4.22 5.6 7.5 10 13.3 17.8 23.7 31.6 42.2 56 75; do
  ( ./asimov_ee -dm2 $D -sel 1 2>/dev/null | grep RESULT > oe_$D.txt ) &
done
wait
note "stage6 toy-free ee curve done"

{ echo "==================== OVERNIGHT SUMMARY $(date '+%F %H:%M %Z')"
  echo; echo "--- regression:"; grep REGRESSION $LOG
  echo; echo "--- NuMI-only vs published NuMI-only exclusion:"
  $ROOT -l -b -q numi_compare.C 2>/dev/null | grep -A20 "NuMI-only DATA"
  echo; echo "--- appearance rows (data/median/edges vs published):"
  $ROOT -l -b -q compare_rows.C 2>/dev/null | grep -E "final2|fcboth|asimov|dm2="
  echo; echo "--- raw toy-free appearance (oa_*.txt) and ee (oe_*.txt) written, plot tomorrow"
} > overnight_summary.txt 2>&1
note "OVERNIGHT QUEUE COMPLETE"
