"""xTB pre-relaxation for scan points: move one distance to a target, restrain all other reactive distances at input values.
usage: xtb_pre.py IN.xyz OUT.xyz i j target"""
import sys; sys.path.insert(0,'qm'); from common import *; import xtbtools
xtbtools.XTB=os.path.abspath('tools/xtb-dist/bin/xtb')
meta=json.load(open('qm/WT_xtal_S_HNE_thiolate.json')); L=meta['labels']
ls=open(sys.argv[1]).read().split('\n'); n=int(ls[0]); nf=(len(ls)-1)//(n+2); f=ls[(nf-1)*(n+2):]
at=[(l.split()[0],np.array(l.split()[1:4],float)) for l in f[2:2+n]]
oi,oj,ot=int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5])
P=[('CYS340:SG','HNE:C1'),('CYS340:SG','HNE:C3'),('CYS340:SG','NAD:C4N'),('HNE:C1-H','NAD:C4N'),('HNE:O1','CYS340:N-H'),('CYS340:SG','NAD:C5N'),('CYS340:SG','NAD:C3N')]
cons=[]
for a,b in P:
    i,j=L.index(a),L.index(b)
    d=ot if (i,j)==(oi,oj) else xtbtools.dist(at,i,j)
    cons.append((i,j,d))
at2,e=xtbtools.xtb(at,meta['charge'],meta['frozen'],sys.argv[2].replace('.xyz',''),cons=cons,fc=1.0)
save(sys.argv[2],at2,meta,'xtb pre-relaxed to %d-%d %.2f E=%f'%(oi,oj,ot,e))
print('done',oi,oj,ot,'xtb E',e,flush=True)
