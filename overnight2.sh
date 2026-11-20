#!/bin/bash
# Follow-on queue: waits for overnight.sh, then
#  8. toy-free numu-disappearance curve (third published observable)
#  9. full 60x60 grid at production granularity (final2 otherwise identical)
# 10. append both to overnight_summary.txt
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
LOG=overnight.log
ROOT=/home/jjo/root-build/bin/root
note(){ date "+%H:%M:%S $1" >> $LOG; }
note "overnight2 armed"
while ! grep -q "OVERNIGHT QUEUE COMPLETE" $LOG; do sleep 300; done

rm -f om_*.txt
for D in 0.1 0.18 0.32 0.56 0.75 1.0 1.33 1.78 2.37 3.16 4.22 5.6 7.5 10 13.3 17.8 23.7 31.6 42.2 56 75; do
  ( ./asimov_mumu -dm2 $D -sel 1 2>/dev/null | grep RESULT > om_$D.txt ) &
done
wait
note "stage8 toy-free mumu curve done"

rm -rf output_3p1_grid60 logs_grid60; mkdir -p logs_grid60
for j in $(seq 0 18); do
  ./scan_3p1_exact -j $j -n 19 -t 10000 -m 1000 -k 50 -gdm2 60 -gamp 60 \
      -toyclip 1 -o output_3p1_grid60 > logs_grid60/job_$j.log 2>&1 &
done
wait
note "stage9 60x60 grid done"
$ROOT -l -b -q 'plot_3p1_exact.C("output_3p1_grid60", 60, 60)' > extract_grid60.txt 2>&1
mv contour_3p1_exact.root contour_3p1_grid60.root 2>/dev/null
{ echo; echo "--- stage9: 60x60 production-granularity grid vs published:"
  $ROOT -l -b -q grid60_compare.C 2>/dev/null | grep -A12 "60x60"
  echo "--- stage8: toy-free mumu curve in om_*.txt (compare tomorrow vs note_numuDIS file)"
} >> overnight_summary.txt 2>&1
note "OVERNIGHT2 COMPLETE"
