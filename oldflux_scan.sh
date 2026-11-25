#!/bin/bash
# Stale-flux hypothesis: published median/bands generated with the PRE-PATCH
# flux, data/asimov regenerated after. Run the kink rows with input2's old
# XsFlux_edit under the otherwise-final production config, plus controls.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
OLDFLUX=/home/jjo/Work/MicroBooNE/LEEana/BNBNuMI_TOsc_input2/XsFlux_edit/
date "+%H:%M:%S oldflux scan start" > oldflux.log
for R in 46 47 48; do
  rm -rf test_oldflux_r$R
  for j in 0 1 2; do ./scan_3p1_exact -j $j -n 3 -t 10000 -m 2000 -k 50 -gdm2 80 -gamp 60 \
      -toyclip 0 -t14max 0.9963 -t24max 0.955 -fluxdir $OLDFLUX -row $R -o test_oldflux_r$R > /dev/null 2>&1 &
  done
done
wait
date "+%H:%M:%S peak rows done" >> oldflux.log
for R in 40 61; do
  rm -rf test_oldflux_r$R
  for j in 0 1 2; do ./scan_3p1_exact -j $j -n 3 -t 10000 -m 2000 -k 50 -gdm2 80 -gamp 60 \
      -toyclip 0 -t14max 0.9963 -t24max 0.955 -fluxdir $OLDFLUX -row $R -o test_oldflux_r$R > /dev/null 2>&1 &
  done
done
wait
date "+%H:%M:%S OLDFLUX SCAN COMPLETE" >> oldflux.log
