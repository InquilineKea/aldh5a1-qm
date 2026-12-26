#!/bin/bash
# sequential GPU job queue: runs the first line of runs/queue.txt, removes it only after it finishes (jobs are resumable,
# so a VM restart just re-runs the interrupted line). One job at a time.
cd "$(dirname "$0")/.."
export LD_LIBRARY_PATH=$PWD/env/lib/python3.10/site-packages/cutensor/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}  # cuTENSOR: without it the DF Hessian OOMs on the T4
while true; do
  if [ -s runs/queue.txt ]; then
    cmd=$(head -1 runs/queue.txt)
    echo "$(date -u +%FT%TZ) START $cmd" >> runs/queue.log
    bash -c "$cmd"; rc=$?; echo "$(date -u +%FT%TZ) END rc=$rc $cmd" >> runs/queue.log
    grep -qxF -- "$cmd" runs/queue.txt && sed -i "0,/^/{/^/d}" runs/queue.txt
  else sleep 20; fi
done
