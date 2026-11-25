#!/bin/bash
# Overnight 2026-11-24. Chains after the definitive prodgrid:
#  1. data-curve verification on the FULL extraction (the veto check)
#  2. high-stat core rows: 4000 SM toys at rows 45/46/47/48/49 (2.1-3.0 eV2),
#     production config, to pin the residual core shape at ~1%
#  3. toy-free fine ladder across 1.8-3.4 eV2 under the production lattice
#  4. NuMI-only under the final config, 9 rows (regression of a matched curve)
#  5. summary -> prod_summary.txt
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
LOG=overnight4.log
ROOT=/home/jjo/root-build/bin/root
note(){ date "+%H:%M:%S $1" >> $LOG; }
note "overnight4 armed"
until grep -q "PRODGRID COMPLETE" prodgrid.log; do sleep 120; done
note "prodgrid done"

# --- 1. data-curve veto check, full curve, prod vs flipgrid vs published
cat > datacheck.C <<'EOC'
void datacheck(){
  TFile a("contour_3p1_prod.root"), b("contour_3p1_flipgrid.root"), c("contour_3p1_final2.root");
  TGraph*ga=(TGraph*)a.Get("g_data_thiswork");TGraph*gb=(TGraph*)b.Get("g_data_thiswork");TGraph*gc=(TGraph*)c.Get("g_data_thiswork");
  TFile fr("/home/jjo/Work/MicroBooNE/natureReproducer/data/BNBNuMI_3p1_data_median_brazil_asimov_Apeparance.root");
  TGraph*pd=(TGraph*)fr.Get("gh_meas");
  auto ev=[](TGraph*g,double y)->double{ if(!g)return -1; for(int k=0;k<g->GetN()-1;k++){double x0,y0,x1,y1;g->GetPoint(k,x0,y0);g->GetPoint(k+1,x1,y1);
    if((y0-y)*(y1-y)<=0&&y0!=y1&&x0>0&&x1>0) return exp(log(x0)+(log(x1)-log(x0))*(log(y/y0))/(log(y1/y0)));} return -1.;};
  printf("\nDATA CURVE (the veto), ratios ours/published:\n   dm2    prod   flip   final2\n");
  double s1=0,s2=0,s3=0; int n=0;
  for(double d : {0.15,0.25,0.335,0.5,0.668,1.059,1.5,2.113,2.371,2.661,2.985,3.35,3.758,4.217,6.683,11.885,21.135,42.17}){
    double ra=ev(ga,d)/ev(pd,d), rb=ev(gb,d)/ev(pd,d), rc=ev(gc,d)/ev(pd,d);
    printf("%7.3f  %5.3f  %5.3f  %5.3f\n",d,ra,rb,rc);
    if(ra>0&&rb>0&&rc>0){ s1+=fabs(log(ra)); s2+=fabs(log(rb)); s3+=fabs(log(rc)); n++; }
  }
  printf("mean |log ratio|: prod %.4f  flip %.4f  final2 %.4f  (lower is better)\n",s1/n,s2/n,s3/n);
}
EOC
$ROOT -l -b -q datacheck.C > data_veto.txt 2>&1
note "stage1 data veto check done"

# --- 2. high-stat core rows
for R in 45 46 47 48 49; do
  rm -rf test_core_r$R
  for j in 0 1 2 3 4 5; do ./scan_3p1_exact -j $j -n 6 -t 10000 -m 4000 -k 50 -gdm2 80 -gamp 60 \
      -toyclip 0 -t14max 0.9963 -t24max 0.955 -row $R -o test_core_r$R > /dev/null 2>&1 & done
  wait
  note "core row $R done"
done

# --- 3. toy-free fine ladder across the core
rm -f cr_*.txt
for D in 1.78 1.88 2.00 2.11 2.24 2.37 2.51 2.66 2.82 2.99 3.16 3.35; do
  ( ./asimov_curve -dm2 $D -sel 1 -t14max 0.9963 -t14min 1e-4 -tmax 0.955 2>/dev/null | grep RESULT > cr_$D.txt ) &
done
wait
note "stage3 toy-free core ladder done"

# --- 4. NuMI-only under the final config
for R in 30 40 47 52 61 72; do
  rm -rf test_numiprod_r$R
  for j in 0 1 2 3; do ./scan_3p1_exact -j $j -n 4 -t 10000 -m 100 -k 50 -gdm2 80 -gamp 60 \
      -toyclip 0 -t14max 0.9963 -t24max 0.955 -sub 2 -row $R -o test_numiprod_r$R > /dev/null 2>&1 & done
done
wait
note "stage4 NuMI-only final-config done"

{ echo "==================== PROD SUMMARY $(date '+%F %H:%M %Z')"
  echo; echo "--- full-curve ratios (production recipe + lattice bounds):"; cat prod_compare.txt | grep -A20 "PRODGRID"
  echo; echo "--- data-curve veto check:"; cat data_veto.txt | grep -A22 "DATA CURVE"
  echo; echo "--- toy-free core ladder (2.1-3.0 eV2 residual):"; cat cr_*.txt | awk '{print $3, $17}' | sort -g
} > prod_summary.txt 2>&1
note "OVERNIGHT4 COMPLETE"
