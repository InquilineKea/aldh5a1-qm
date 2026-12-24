"""Reactive (oxyanion-hole) pose, parent recipe: staged GFN2-xTB/ALPB(ether) restrained optimisations (fc 1.0, frozen caps),
restraints (S..C1, aldehyde-H..NAD C4N, O1..Asn205 ND2) tightened over 9 stages, SG..C4N held at 3.7 A. Starting guess only.
usage: build_reactive.py START.opt.xyz OUTTAG"""
import sys; sys.path.insert(0,'qm'); from common import *; from xtbtools import xtb, dist
at,m=load(sys.argv[1]); out=sys.argv[2]; L=m['labels']; R=[l.split(':')[0] for l in L if l.endswith(':C1-H')][0]
i=lambda l: L.index(l); S,C1,H1,O1,ND2,C4N=i('CYS340:SG'),i(R+':C1'),i(R+':C1-H'),i(R+':O1'),i('ASN205:ND2'),i('NAD:C4N')
FC=float(sys.argv[3]) if len(sys.argv)>3 else 1.0
stages=[(3.4,4.2,5.5),(3.3,3.6,4.6),(3.2,3.1,3.8),(3.2,2.7,3.2),(3.0,2.6,3.0),(2.6,2.6,3.0),(2.3,2.6,3.0),(2.1,2.6,2.95),(1.95,2.6,2.9)]
for k,(a,b,c) in enumerate(stages):
    d_=f'{out}.xtb{k}.xtb/xtbopt.xyz'
    if os.path.exists(d_) and os.path.exists(f'{out}.xtb{k}.xtb/.xtboptok'):  # resume
        l_=open(d_).read().split('\n'); at=[(q.split()[0],np.array(q.split()[1:4],float)) for q in l_[2:2+len(at)]]; continue
    at,e=xtb(at,m['charge'],m['frozen'],f'{out}.xtb{k}',cons=[(S,C1,a),(H1,C4N,b),(O1,ND2,c),(S,C4N,3.7)],fc=FC,fixmode='constrain')
    print('stage %d E %.6f  S-C1 %.2f H-C4N %.2f O-ND2 %.2f S-C4N %.2f O-N340 %.2f'%(k,e,dist(at,S,C1),dist(at,H1,C4N),dist(at,O1,ND2),dist(at,S,C4N),dist(at,O1,i('CYS340:N'))),flush=True)
m=dict(m); [m.pop(k,None) for k in list(m) if k not in('charge','frozen','labels','source','state')]
m['pose']='reactive (oxyanion-hole) pose: staged GFN2-xTB restraints from '+sys.argv[1]
# xtb '$constrain atoms' only keeps the frozen set rigid internally: superpose it back onto the original frame (Kabsch)
at0,_=load(sys.argv[1]); F=m['frozen']; P=np.array([at[k][1] for k in F]); Q=np.array([at0[k][1] for k in F]); pc,qc=P.mean(0),Q.mean(0)
U,s_,Vt=np.linalg.svd((P-pc).T@(Q-qc)); d=np.sign(np.linalg.det(U@Vt)); Rm=U@np.diag([1,1,d])@Vt
X=(np.array([x for s,x in at])-pc)@Rm+qc; print('frozen-set rmsd after superposition %.3f A'%np.sqrt(((X[F]-Q)**2).sum(1).mean()))
X[F]=Q; save(out+'.xyz',[(at[k][0],X[k]) for k in range(len(at))],m)
