"""Displace a structure along the k-th lowest partial-Hessian normal mode (k=0 lowest). usage: X.opt.xyz X.hessian.npy k amp_A OUT.xyz
Used to leave small spurious imaginary modes before re-optimising."""
import sys; sys.path.insert(0,'qm'); from common import *
from pyscf.data import elements
at,m=load(sys.argv[1]); H=np.load(sys.argv[2]); k=int(sys.argv[3]); amp=float(sys.argv[4]); n=len(at); H=H.reshape(3*n,3*n)
act=[i for i in range(n) if i not in m['frozen']]; idx=np.array([3*i+c for i in act for c in range(3)])
ms=np.array([elements.MASSES[elements.charge(at[i][0])] for i in act]); w=np.repeat(ms,3)**-0.5
ev,V=np.linalg.eigh(H[np.ix_(idx,idx)]*np.outer(w,w)); d=(V[:,k]*w).reshape(-1,3); d*=amp/np.abs(np.linalg.norm(d,axis=1)).max()
L=m['labels']; o=np.argsort(-np.linalg.norm(d,axis=1))[:6]; print('eig',ev[:4],'largest',[(L[act[i]],round(float(np.linalg.norm(d[i])),2)) for i in o])
X=np.array([x for s,x in at]); X[act]+=d
m={q:m[q] for q in ('charge','frozen','labels','source','state','pose') if q in m}; save(sys.argv[5],[(at[i][0],X[i]) for i in range(n)],m)
