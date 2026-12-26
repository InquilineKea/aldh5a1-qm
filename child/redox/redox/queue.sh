#!/bin/bash
# sequential, restartable GPU job queue: lines of redox/jobs.txt are "TAG|shell command"; finished tags get redox/done/TAG
cd ~/repos/aldh5a1; mkdir -p redox/done redox/log
exec 9>redox/.lock; flock -n 9 || { echo already running; exit 1; }
while :; do
  n=0
  while IFS='|' read -r tag cmd; do
    [ -z "$tag" ] && continue; [ -e redox/done/$tag ] && continue; [ -e redox/done/$tag.FAILED ] && continue
    echo "start $tag $(date -u +%F_%T)" >> redox/queue.log
    bash -c "$cmd" >> redox/log/$tag.log 2>&1; rc=$?
    [ $rc -eq 0 ] && touch redox/done/$tag || touch redox/done/$tag.FAILED
    echo "end $tag rc=$rc $(date -u +%F_%T)" >> redox/queue.log; n=1; break
  done < redox/jobs.txt
  [ $n -eq 0 ] && { sleep 20; [ -e redox/STOP ] && break; }
done
