#!/bin/sh
# Starts the 4 HG01887 streaming workers (one per HiFi BAM) at lowest priority, keeps the Mac awake while
# they run, and returns. Resumable: rerun after any interruption. Run from the project root.
cd "$(dirname "$0")/../.." || exit 1
R=audit/results
for i in 0 1 2 3; do
  nohup nice -n 19 .venv/bin/python3 -u audit/scripts/21_hg01887_hifi_stream_phasing.py worker $i >> $R/21_hg01887_f$i.stdout 2>&1 &
  echo $! >> $R/21_hg01887.pids
done
nohup caffeinate -is -w "$(tail -1 $R/21_hg01887.pids)" >/dev/null 2>&1 &
