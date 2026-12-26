import numpy as np, re
from scipy.spatial import cKDTree
L=[l for l in open('structures/2W8Q.pdb')]
ops={}
for l in L:
    m=re.match(r'REMARK 350   BIOMT(\d)\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)',l)
    if m:
        ops.setdefault(int(m.group(2)),np.zeros((3,4)))[int(m.group(1))-1]=[float(m.group(i)) for i in range(3,7)]
at=[(l[17:20],int(l[22:26]),l[12:16].strip(),np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])) for l in L if l.startswith('ATOM')]
X=np.array([a[3] for a in at]); t0=cKDTree(X)
resid=np.array([a[1] for a in at])
site=X[np.isin(resid,[340,306,205,213,334,498])]
mut=X[np.isin(resid,[180,182])]
print('intra-monomer min dist H180/P182 atoms to active-site residue atoms: %.1f'%np.min(np.linalg.norm(mut[:,None]-site[None],axis=2)))
for k,M in ops.items():
    if k==1: continue
    Y=X@M[:,:3].T+M[:,3]
    d,i=cKDTree(Y).query(X)
    nc=int((d<4).sum())
    if nc==0: continue
    ds=np.min(np.linalg.norm(Y[:,None,:][np.isin(resid,[180,182])]-site[None],axis=2))
    dsite=cKDTree(Y).query(site)[0].min()
    near=sorted(set(resid[cKDTree(X).query(Y[np.isin(resid,[180,182])])[1]][cKDTree(X).query(Y[np.isin(resid,[180,182])])[0]<4.5]))
    print('op',k,'contacts<4A',nc,'| copy H180/P182 -> chainA active site min %.1f A | any copy atom -> active site %.1f A | chainA residues touching copy 180/182:'%(ds,dsite),near)
np.save('structures/biomt_ops.npy',np.array([ops[k] for k in sorted(ops)]))
