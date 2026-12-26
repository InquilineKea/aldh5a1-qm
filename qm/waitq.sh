#!/bin/bash
# usage: waitq.sh N  -> block until N more queue lines are done; print status
cd /home/ubuntu/repos/aldh5a1-qm; n=$(wc -l < qm/queue.done); while [ $(wc -l < qm/queue.done) -lt $((n+$1)) ]; do sleep 60; done; date; tail -$((2*$1+1)) logs/gpuq.log | cut -c1-120
