#!/bin/bash
# usage: waitjob.sh OUTFILE MAXSEC ; returns when no env/bin/python job is alive or timeout
t=0; while pgrep -f "env/bin/python" >/dev/null && [ $t -lt $2 ]; do sleep 8; t=$((t+8)); printf .; done
echo; tail -4 $1 | cut -c1-400; date
