#!/bin/bash
# wait.sh LOG: waits up to 9.5 minutes for the end of a run that writes LOG, then shows the last lines and how far it is. If the run has vanished (the machine was restarted), it is started again and goes on from its last kept state
cd "$(dirname "$0")"; L=${1:-run.log}; E='^READY|^NO NEW|^QUIET|^NO 48|^NOTE no days|^OK twin|^NOTE no twin'; grep -q all.py running.json 2>/dev/null && [ "$L" = run.log ] || E="$E|^[A-Za-z]*Error"
for i in $(seq 113); do
  grep -qE "$E" "$L" 2>/dev/null && break
  if [ -f running.json ] && ! python3 prog.py alive; then sleep 4; grep -qE "$E" "$L" 2>/dev/null && break; X=$(python3 prog.py again); echo "$X"; case "$X" in GONE*) break;; esac; fi
  sleep 5
done
tail -c 300 "$L"; echo; python3 prog.py
