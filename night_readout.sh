#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
until grep -q "FCFINAL2 COMPLETE" fcfinal2.log 2>/dev/null; do sleep 120; done
{ echo "==== PHASE 1 MECHANICAL READOUT $(date '+%F %H:%M %Z')"
  echo; echo "---- full table (auto-generated):"; cat fcfinal2_compare.txt
  echo; echo "---- distribution check vs production files:"
  /home/jjo/root-build/bin/root -l -b -q dist_fcfinal2.C 2>/dev/null
} > phase1_readout.txt 2>&1
date "+%F %H:%M:%S NIGHT READOUT COMPLETE" >> fcfinal2.log
