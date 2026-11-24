#!/bin/bash
# Remove the off-lattice t24->1 corner across the dip region only.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
rm -f bd_*.txt
date "+%H:%M:%S boundip start" > boundip.log
for D in 2.113 2.371 2.661 2.985 3.350 3.758 4.217 4.732; do
  ( ./asimov_curve -dm2 $D -sel 1 -t14max 0.9963 -t14min 1e-4 -tmax 0.955 2>/dev/null | grep RESULT > bd_$D.txt ) &
done
wait
date "+%H:%M:%S BOUNDIP COMPLETE" >> boundip.log
