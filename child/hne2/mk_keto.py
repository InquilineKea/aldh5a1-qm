"""move GLU306:OE2-H onto HNE:C2 to build the protonated keto/aldehyde Michael adduct.
usage: mk_keto.py IN.opt.xyz OUT.xyz"""
import sys; sys.path.insert(0,'qm'); from common import *
at,m=load(sys.argv[1]); L=m['labels']
X=np.array([x for s,x in at])
ih,io,ic2=L.index('GLU306:OE2-H'),L.index('GLU306:OE2'),L.index('HNE:C2')
# place H 1.05 A from C2 along the direction bisecting C2's planar arrangement, on the face opposite O1-C1 axis
c2=X[ic2]; d=c2-X[io]; d/=np.linalg.norm(d)
X[ih]=c2+d*1.05
at2=[(s,x) for (s,_),x in zip(at,X)]
save(sys.argv[2],at2,m,'keto form guess: Glu306 OE2-H moved to HNE C2')
print('written',sys.argv[2],'H-C2',round(float(np.linalg.norm(X[ih]-c2)),3),'H-OE2',round(float(np.linalg.norm(X[ih]-X[io])),3))
