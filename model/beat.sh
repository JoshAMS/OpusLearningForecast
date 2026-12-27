#!/bin/bash
# beat.sh: a short report on how the run is doing, into log.txt. The core page keeps the newest one, so that a run that stops can be understood later
cd "$(dirname "$0")"
{ echo "report at $(date -u +%FT%TZ)"; echo "started $(stat -c %w run.log 2>/dev/null) cores $(nproc)"; pgrep -fa 'all.py|step.py|long.py|core511|core255|core85|us6|why.py' | cut -c1-90; free -m; df -h . | tail -1; ls -lat --time-style=+%T | head -8 | cut -c20-; echo '--- run.log'; tail -c 5000 run.log; echo '--- step0.log'; [ -f step0.log ] && grep -v ECCODES step0.log | cut -c1-260 | tail -c 9000; echo '--- step1.log'; [ -f step1.log ] && grep -v ECCODES step1.log | cut -c1-260 | tail -c 5000; true; } > log.txt 2>&1
exit 0
