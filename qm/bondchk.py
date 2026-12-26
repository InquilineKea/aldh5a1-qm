"""usage: bondchk.py REF.xyz TRAJ_optim.xyz -> bonds broken/formed and largest displacements, last frame vs REF"""
import sys,numpy as np; sys.path.insert(0,'qm'); from common import *
at,m=load(sys.argv[1]); L=m['labels']; n=len(at)
Ls=open(sys.argv[2]).read().split('\n'); fr=Ls[-(n+3):] if Ls[-1]=='' else Ls[-(n+2):]
X=np.array([l.split()[1:4] for l in fr[2:2+n]],float); X0=np.array([x for s,x in at]); el=[s for s,x in at]
def bonds(X):
    b=set()
    for i in range(n):
        for j in range(i):
            r=np.linalg.norm(X[i]-X[j]); lim=1.3 if 'H' in (el[i],el[j]) else (2.2 if 'S' in (el[i],el[j]) else 1.75)
            if r<lim: b.add((j,i))
    return b
b0,b1=bonds(X0),bonds(X)
print('broken',[(L[i],L[j]) for i,j in b0-b1]); print('formed',[(L[i],L[j]) for i,j in b1-b0])
mv=np.linalg.norm(X-X0,axis=1); o=np.argsort(-mv)[:8]; print([(L[i],round(float(mv[i]),2)) for i in o])
