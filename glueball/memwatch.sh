#!/bin/bash
# memwatch.sh -- one line every 5 min: memory in use and the five largest
# processes by RSS. Installed in the eying crontab on bigbang to catch, after
# the fact, whatever holds a large slice of the unified memory pool and throttles
# a lattice run (2026-11-15/16: ~17 GB freed at 00:45 doubled run19's speed).
# Remove with: crontab -l | grep -v memwatch.sh | crontab -
LOG=$HOME/massgap/lgt/memwatch.log
ts=$(date '+%F %T')
u=$(free -m | awk '/^Mem:/{print $3}')
top=$(ps -eo rss=,pid=,comm= --sort=-rss 2>/dev/null | head -5 |
      awk '{printf " %s:%dM(pid %d)", $3, $1/1024, $2}')
printf '%s used=%sM |%s\n' "$ts" "$u" "$top" >> "$LOG"
# keep the file bounded (~3000 lines, about 2 weeks at 5 min)
if [ "$(wc -l < "$LOG")" -gt 3000 ]; then
  tail -n 2000 "$LOG" > "$LOG.tmp" && mv "$LOG.tmp" "$LOG"
fi
