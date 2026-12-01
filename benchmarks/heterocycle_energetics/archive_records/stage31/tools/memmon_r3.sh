#!/bin/zsh
# Stage-31 memory/power monitor (read-only): every 30 s, swap, free memory, the 4 largest python RSS (GB), power and lid, into $1/MEMORY_MONITOR.log.
# Ends when $1/STOP_MEMMON exists.
D=$1
while [ ! -f $D/STOP_MEMMON ]; do
  SW=$(sysctl -n vm.swapusage | sed 's/.*used = \([0-9.]*M\).*/\1/')
  FR=$(memory_pressure | tail -1 | sed 's/.*: //')
  TOP=$(ps -axo rss=,command= | grep "[r]l_cdftrsp/bin/python" | sort -nr | head -4 | awk '{printf "%.1f ", $1/1048576}')
  LID=$(ioreg -r -k AppleClamshellState -d 4 | grep -o '"AppleClamshellState" = [A-Za-z]*' | awk '{print $3}')
  PW=$(pmset -g batt | grep -o "'.*'" | tr -d "'"); PCT=$(pmset -g batt | grep -o '[0-9]*%')
  echo "$(date '+%Y-%m-%dT%H:%M:%S') swap_used=$SW free=$FR py_rss_GB=[$TOP] power=$PW $PCT lid_closed=$LID" >> $D/MEMORY_MONITOR.log
  sleep 30
done
