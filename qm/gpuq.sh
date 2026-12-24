#!/bin/bash
# serial GPU queue: one command per line in qm/queue.txt; finished lines are logged in qm/queue.done
export LD_LIBRARY_PATH=/home/ubuntu/repos/aldh5a1-qm/env/lib/python3.10/site-packages/cutensor/lib
cd /home/ubuntu/repos/aldh5a1-qm; touch qm/queue.txt qm/queue.done
while true; do
  n=$(wc -l < qm/queue.done); line=$(sed -n "$((n+1))p" qm/queue.txt)
  if [ -z "$line" ]; then sleep 20; continue; fi
  echo "$(date +%F_%T) START $line" >> logs/gpuq.log; bash -c "$line"; echo "$(date +%F_%T) END rc=$? $line" >> logs/gpuq.log; echo "$line" >> qm/queue.done
done
