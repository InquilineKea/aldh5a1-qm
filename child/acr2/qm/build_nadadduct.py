"""Starting guess for the Cys340-S-C4N(NAD) adduct: GFN2-xTB with S..C4N restrained stepwise to 1.90 A. usage: IN.opt.xyz OUT.xyz"""
import sys; sys.path.insert(0,'qm'); from common import *; from xtbtools import xtb, dist
at0,m=load(sys.argv[1]); at=at0; L=m['labels']; S,C4=L.index('CYS340:SG'),L.index('NAD:C4N')
for k,r in enumerate((3.3,2.8,2.4,2.1,1.9)):
    at,e=xtb(at,m['charge'],m['frozen'],f'{sys.argv[2]}.xtb{k}',cons=[(S,C4,r)],fc=1.0,fixmode='constrain'); print(k,r,e,dist(at,S,C4),flush=True)
F=m['frozen']; P=np.array([at[k][1] for k in F]); Q=np.array([at0[k][1] for k in F]); pc,qc=P.mean(0),Q.mean(0)
U,s_,Vt=np.linalg.svd((P-pc).T@(Q-qc)); d=np.sign(np.linalg.det(U@Vt)); X=(np.array([x for s,x in at])-pc)@(U@np.diag([1,1,d])@Vt)+qc
print('frozen rmsd %.3f'%np.sqrt(((X[F]-Q)**2).sum(1).mean())); X[F]=Q
m={k:m[k] for k in ('charge','frozen','labels','source') if k in m}; m['state']='Cys340-S-C4N(NAD) covalent adduct / GluH (xTB starting guess)'
save(sys.argv[2],[(at[k][0],X[k]) for k in range(len(at))],m)
