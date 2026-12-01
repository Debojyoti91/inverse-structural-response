#!/bin/zsh
# Stage-31 Release-2 memory monitor (read-only): every 30 s, swap use, free-memory %, and the 4 largest python RSS (GB). Ends when run/release2/STOP_MEMMON exists.
D=/Users/ddas/Downloads/SI_GEOMETRIES/Pyscf_calc_run/stage31/run/release2
while [ ! -f $D/STOP_MEMMON ]; do
  SW=$(sysctl -n vm.swapusage | sed 's/.*used = \([0-9.]*M\).*/\1/')
  FR=$(memory_pressure | tail -1 | sed 's/.*: //')
  TOP=$(ps -axo rss=,command= | grep "[r]l_cdftrsp/bin/python" | sort -nr | head -4 | awk '{printf "%.1f ", $1/1048576}')
  LID=$(ioreg -r -k AppleClamshellState -d 4 | grep -o '"AppleClamshellState" = [A-Za-z]*' | awk '{print $3}')
  PW=$(pmset -g batt | grep -o "'.*'" | tr -d "'"); PCT=$(pmset -g batt | grep -o '[0-9]*%')
  echo "$(date '+%Y-%m-%dT%H:%M:%S') swap_used=$SW free=$FR py_rss_GB=[$TOP] power=$PW $PCT lid_closed=$LID" >> $D/MEMORY_MONITOR.log
  sleep 30
done
