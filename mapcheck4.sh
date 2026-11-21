#!/bin/bash
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
for I in 66 70 75 80; do
  ./check_dchi2_map /home/jjo/tmp/claude-27245/-home-jjo-Work-MicroBooNE/b5405113-17d1-400d-92bc-5c0fef23f6ba/scratchpad/slice_$I.dat > /home/jjo/tmp/claude-27245/-home-jjo-Work-MicroBooNE/b5405113-17d1-400d-92bc-5c0fef23f6ba/scratchpad/mapcheck_$I.txt 2>&1 &
done
wait
date "+%H:%M:%S MAPCHECK4 COMPLETE" >> overnight.log
