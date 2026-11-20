#!/bin/bash
# fires the k400 strip test after the dm80 run finishes.
# watches via filesystem/process-count without self-matching patterns.
cd /home/jjo/Work/MicroBooNE/ToAll_basic_nospeedup
while [ "$(ps -C scan_3p1_exact -o pid= | wc -l)" -gt 0 ]; do sleep 120; done
sleep 30
./run_k400_strip.sh >> logs_k400strip_runner.log 2>&1
