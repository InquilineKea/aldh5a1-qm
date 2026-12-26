#!/bin/bash
# resumable sequential MD queue (one GPU job at a time); safe to restart at any time.
cd ~/repos/aldh5a1; export PATH=$PWD/mamba/envs/md/bin:$PATH
pgrep -f "scripts/06[bc]_run_md" > /dev/null && exit 1
for job in "WT 12 1" "H180Y 12 1" "P182L 12 1" "WT 5 2" "H180Y 5 2" "P182L 5 2"; do set -- $job
  [ -e md/$1/done_s$3 ] && continue
  echo "start/resume $1 s$3 ${2}ns $(date)" >> logs/run_all.log
  python scripts/06c_run_md_resumable.py $1 $2 $3 >> logs/md_${1}_s$3.log 2>&1 && touch md/$1/done_s$3
  echo "end $1 s$3 rc=$? $(date)" >> logs/run_all.log
done
echo "ALL DONE $(date)" >> logs/run_all.log
