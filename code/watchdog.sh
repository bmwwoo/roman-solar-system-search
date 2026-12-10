#!/bin/bash
# Safety net for the shared machine: while the catalogue chain runs, kill any trawl/vet process whose memory exceeds 24 GB.
while ps -axo command | grep -q "code/chain[.]sh"; do
  ps -axo pid,rss,command | grep -E "code/(trawl|vet)[.]py" | while read pid rss cmd; do
    if [ "$rss" -gt 24000000 ]; then echo "$(date) killing $pid rss $rss $cmd" >> logs/watchdog.log; kill "$pid"; fi
  done
  sleep 60
done
echo WATCHDOGDONE
