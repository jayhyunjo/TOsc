#!/bin/bash
# DEFINITIVE CONFIGURATION: production toy recipe (flip pred<2 + re-throw,
# the ec53810 vintage) AND the production lattice bounds (t14 <= 0.9963,
# t24 <= 0.955). Everything else as final2.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
rm -rf output_3p1_prod logs_prod; mkdir -p logs_prod
date "+PRODGRID START %H:%M %Z" > prodgrid.log
for j in $(seq 0 18); do
  ./scan_3p1_exact -j $j -n 19 -t 10000 -m 1000 -k 50 -gdm2 80 -gamp 60 \
      -toyclip 0 -t14max 0.9963 -t24max 0.955 -o output_3p1_prod > logs_prod/job_$j.log 2>&1 &
done
wait
date "+PRODGRID SCAN DONE %H:%M %Z" >> prodgrid.log
ROOT=/home/jjo/root-build/bin/root
$ROOT -l -b -q 'plot_3p1_exact.C("output_3p1_prod", 80, 60)' > extract_prod.txt 2>&1
mv contour_3p1_exact.root contour_3p1_prod.root 2>/dev/null
mv contour_3p1_exact.png  contour_3p1_prod.png  2>/dev/null
sed -e 's/contour_3p1_flipgrid.root/contour_3p1_prod.root/' -e 's/void vplots_flip()/void vplots_prod()/' \
    -e 's/verdict_%s_flipgrid.png/verdict_%s_prod.png/' vplots_flip.C > vplots_prod.C
sed -e 's/contour_3p1_flipgrid.root/contour_3p1_prod.root/' -e 's/void flipgrid_compare()/void prod_compare()/' \
    -e 's/FLIPGRID (production recipe)/PRODGRID (production recipe + lattice bounds)/' flipgrid_compare.C > prod_compare.C
$ROOT -l -b -q vplots_prod.C >> prodgrid.log 2>&1
$ROOT -l -b -q prod_compare.C > prod_compare.txt 2>&1
date "+PRODGRID COMPLETE %H:%M %Z" >> prodgrid.log
