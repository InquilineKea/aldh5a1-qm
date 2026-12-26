#!/bin/bash
# disulfide forced in the 2W8O (reduced) frame: pull the dithiol S...S to 3.8 A in 4 stages (closed shell), remove both HG, restrain S-S 2.7 then 2.05, release.
set -e; P=env/bin/python; prev=redox/O_SH.opt.xyz
for d in 7.5 6.0 4.8 3.8; do t=redox/O_SS.pullSH_$d; [ -e $t.opt.xyz ] || $P qm/run_opt.py $prev $t --set 12 30 $d --maxsteps 50; prev=$t.opt.xyz; done
$P redox/build.py delH $prev redox/O_SS.start.xyz both; $P - <<'EOF'
import json; m=json.load(open('redox/O_SS.start.json')); m['charge']=0; json.dump(m,open('redox/O_SS.start.json','w'))
EOF
prev=redox/O_SS.start.xyz
for d in 2.7 2.05; do t=redox/O_SS.pullSS_$d; [ -e $t.opt.xyz ] || $P qm/run_opt.py $prev $t --set 12 29 $d --maxsteps 50; prev=$t.opt.xyz; done
cp $prev redox/O_SS.xyz; cp ${prev%.xyz}.json redox/O_SS.json
$P qm/run_opt.py redox/O_SS.xyz redox/O_SS && redox/freq.sh redox/O_SS
