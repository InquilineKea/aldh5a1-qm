#!/bin/bash
# stop the queue and any running QM job
for p in $(pgrep -f 'qm/queue.sh|run_scan_ts.py|run_opt.py|run_freq.py|run_sp.py'); do [ $p != $$ ] && kill $p; done
