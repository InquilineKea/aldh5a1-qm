"""xTB pre-relaxation (bad-contact relief only) with reactive distances restrained at their input values.
usage: xtb_relax.py IN.xyz|TAG_optim.xyz OUT.xyz"""
import sys; sys.path.insert(0,'qm'); from common import *; import xtbtools
xtbtools.XTB=os.path.abspath('tools/xtb-dist/bin/xtb')
meta=json.load(open('qm/WT_xtal_S_HNE_thiolate.json')); L=meta['labels']
ls=open(sys.argv[1]).read().split('\n'); n=int(ls[0]); nf=(len(ls)-1)//(n+2); f=ls[(nf-1)*(n+2):]
at=[(l.split()[0],np.array(l.split()[1:4],float)) for l in f[2:2+n]]
P=[('CYS340:SG','HNE:C1'),('CYS340:SG','HNE:C3'),('CYS340:SG','NAD:C4N'),('HNE:C1-H','NAD:C4N'),('HNE:O1','CYS340:N-H'),('HNE:O1','NAD:C4N'),('CYS340:SG','NAD:C5N'),('CYS340:SG','NAD:C3N')]
cons=[(L.index(a),L.index(b),xtbtools.dist(at,L.index(a),L.index(b))) for a,b in P]
at2,e=xtbtools.xtb(at,meta['charge'],meta['frozen'],sys.argv[2].replace('.xyz',''),cons=cons,fc=1.0)
save(sys.argv[2],at2,meta,'xtb prerelaxed E=%f'%e)
X0=np.array([x for s,x in at]); X1=np.array([x for s,x in at2]); print('E',e,'rmsd',np.sqrt(((X0-X1)**2).sum(1).mean()),'max',np.sqrt(((X0-X1)**2).sum(1)).max())
for (a,b),c in zip(P,cons): print(a,b,round(c[2],3),round(xtbtools.dist(at2,c[0],c[1]),3))
