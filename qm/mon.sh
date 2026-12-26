#!/bin/bash
# usage: qm/mon.sh TAG  -> step count, last step line, key distances of last frame
cd /home/ubuntu/repos/aldh5a1-qm; f=$1
echo $f steps $(grep -c "^Step" $f.out 2>/dev/null); grep "^Step" $f.out | tail -1 | sed 's/\x1b\[[0-9;]*m//g' | cut -c60-200; grep -E " E .*conv|SCAN|TS |END|NO INT|Error|error" $f.out | tail -8
g=$(ls -t ${f}*_optim.xyz 2>/dev/null | head -1); [ -n "$g" ] && F=$g env/bin/python - <<'P'
import numpy as np,os
L=open(os.environ['F']).read().split('\n'); n=int(L[0]); fr=L[-(n+3):] if L[-1]=='' else L[-(n+2):]
X=np.array([l.split()[1:4] for l in fr[2:2+n]],float); d=lambda i,j: round(float(np.linalg.norm(X[i]-X[j])),2)
print(os.environ['F'],'S-C',d(11,57),'C-H',d(57,58),'H-C4N',d(58,42),'O-ND2',d(59,26),'O-HN340',d(59,4),'S-C4N',d(11,42),'C-O',d(57,59))
P
