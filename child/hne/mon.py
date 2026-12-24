"""usage: mon.py TAG  -> per-step energy and key distances from geomeTRIC trajectory"""
import sys,json,numpy as np
tag=sys.argv[1]; L=json.load(open('qm/WT_xtal_S_HNE_thiolate.json'))['labels']
P=[('CYS340:SG','HNE:C1'),('CYS340:SG','HNE:C3'),('CYS340:SG','NAD:C4N'),('HNE:C1-H','NAD:C4N'),('HNE:C1-H','HNE:C1'),('HNE:O1','CYS340:N-H'),('HNE:O1','CYS340:N'),('HNE:O1','ASN205:ND2'),('GLU306:OE2-H','GLU306:OE2')]
ls=open(tag+'_optim.xyz').read().split('\n'); n=int(ls[0]); fr=[ls[i:i+n+2] for i in range(0,len(ls)-1,n+2)]
sel=fr if len(sys.argv)>2 else fr[-3:]
print(len(fr),'frames;',' '.join(a.split(':')[1]+'-'+b.split(':')[1] for a,b in P))
for f in sel:
    X=np.array([l.split()[1:4] for l in f[2:2+n]],float)
    print(f[1].split()[-1],' '.join('%.3f'%np.linalg.norm(X[L.index(a)]-X[L.index(b)]) for a,b in P))
