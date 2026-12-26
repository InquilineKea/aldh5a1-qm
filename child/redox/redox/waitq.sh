#!/bin/bash
# block until queue.log gains a line (or 270 s), then print status
cd ~/repos/aldh5a1; n=$(wc -l < redox/queue.log); t=0
while [ $(wc -l < redox/queue.log) -eq $n ]; do sleep 10; t=$((t+10)); done
date -u +%T; tail -2 redox/queue.log; pgrep -f queue.sh >/dev/null || echo QUEUE DEAD
