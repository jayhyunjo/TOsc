#!/bin/bash
# CORRECTED DEFINITIVE RUN: fcsel 3 (data fit global over the physical family,
# toy fits inner-region), production recipe and statistics. Replaces fcfinal.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
LOG=fcfinal2.log
note(){ date "+%F %H:%M:%S $1" >> $LOG; }
note "START corrected definitive grid (fcsel 3)"
rm -rf output_3p1_fcfinal2 logs_fcfinal2; mkdir -p logs_fcfinal2
for j in $(seq 0 18); do
  ./scan_3p1_exact -j $j -n 19 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 \
      -toyclip 0 -fc 2 -fcsel 3 \
      -o output_3p1_fcfinal2 > logs_fcfinal2/job_$j.log 2>&1 &
done
wait
note "SCAN DONE"
/home/jjo/root-build/bin/root -l -b -q 'plot_3p1_exact.C("output_3p1_fcfinal2", 80, 60)' > extract_fcfinal2.txt 2>&1
mv contour_3p1_exact.root contour_3p1_fcfinal2.root 2>/dev/null
mv contour_3p1_exact.png  contour_3p1_fcfinal2.png  2>/dev/null
sed -e 's/contour_3p1_prod.root/contour_3p1_fcfinal2.root/' -e 's/void vplots_prod()/void vplots_fcfinal2()/' \
    -e 's/verdict_%s_prod.png/verdict_%s_fcfinal2.png/' vplots_prod.C > vplots_fcfinal2.C
/home/jjo/root-build/bin/root -l -b -q vplots_fcfinal2.C >> extract_fcfinal2.txt 2>&1
sed -e 's/contour_3p1_prod.root/contour_3p1_fcfinal2.root/' -e 's/void prod_compare()/void fcfinal2_compare()/' \
    prod_compare.C > fcfinal2_compare.C
/home/jjo/root-build/bin/root -l -b -q fcfinal2_compare.C > fcfinal2_compare.txt 2>&1
note "FCFINAL2 COMPLETE"
