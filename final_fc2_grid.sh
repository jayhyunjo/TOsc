#!/bin/bash
# THE DEFINITIVE RUN: full 80x60 grid with the exact production construction:
#   per-pseudo-experiment profiling (fc 2), ensembles at each toy's own member,
#   production toy recipe (flip+rethrow, toyclip 0), official lattice bounds,
#   production statistics: 10000 pdf toys, 1000 SM pseudo-experiments, k=50.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
LOG=fcfinal.log
note(){ date "+%F %H:%M:%S $1" >> $LOG; }
note "armed; waiting for fc1/fc2 test rows"
while [ "$(ps -C scan_3p1_exact -o pid= | wc -l)" -gt 0 ]; do sleep 120; done
sleep 10
note "START full fc2 grid"
rm -rf output_3p1_fcfinal logs_fcfinal; mkdir -p logs_fcfinal
for j in $(seq 0 18); do
  ./scan_3p1_exact -j $j -n 19 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 \
      -toyclip 0 -t14max 0.9963 -t24max 0.955 -fc 2 \
      -o output_3p1_fcfinal > logs_fcfinal/job_$j.log 2>&1 &
done
wait
note "SCAN DONE"
/home/jjo/root-build/bin/root -l -b -q 'plot_3p1_exact.C("output_3p1_fcfinal", 80, 60)' > extract_fcfinal.txt 2>&1
mv contour_3p1_exact.root contour_3p1_fcfinal.root 2>/dev/null
mv contour_3p1_exact.png  contour_3p1_fcfinal.png  2>/dev/null
sed -e 's/contour_3p1_prod.root/contour_3p1_fcfinal.root/' -e 's/void vplots_prod()/void vplots_fcfinal()/' \
    -e 's/verdict_%s_prod.png/verdict_%s_fcfinal.png/' vplots_prod.C > vplots_fcfinal.C
/home/jjo/root-build/bin/root -l -b -q vplots_fcfinal.C >> extract_fcfinal.txt 2>&1
sed -e 's/contour_3p1_prod.root/contour_3p1_fcfinal.root/' -e 's/void prod_compare()/void fcfinal_compare()/' \
    prod_compare.C > fcfinal_compare.C
/home/jjo/root-build/bin/root -l -b -q fcfinal_compare.C > fcfinal_compare.txt 2>&1
note "FCFINAL COMPLETE"
