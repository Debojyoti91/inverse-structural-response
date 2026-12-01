#!/bin/zsh
# Stage-31 memory monitor (read-only): every 30 s, swap use, free-memory %, and the 4 largest python RSS (GB). Ends when run/pilot/STOP_MEMMON exists.
OUT=/Users/ddas/Downloads/SI_GEOMETRIES/Pyscf_calc_run/stage31/run/pilot/MEMORY_MONITOR.log
while [ ! -f /Users/ddas/Downloads/SI_GEOMETRIES/Pyscf_calc_run/stage31/run/pilot/STOP_MEMMON ]; do
  SW=$(sysctl -n vm.swapusage | sed 's/.*used = \([0-9.]*M\).*/\1/')
  FR=$(memory_pressure | tail -1 | sed 's/.*: //')
  TOP=$(ps -axo rss=,command= | grep "[r]l_cdftrsp/bin/python" | sort -nr | head -4 | awk '{printf "%.1f ", $1/1048576}')
  echo "$(date '+%Y-%m-%dT%H:%M:%S') swap_used=$SW free=$FR py_rss_GB=[$TOP]" >> $OUT
  sleep 30
done
