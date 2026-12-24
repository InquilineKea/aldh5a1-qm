"""Build (E)-crotonaldehyde (CRO) or (E)-2-hexenal (HEX) by extending an optimised acrolein (ACR) cluster.
The C3-H trans to C1 (dihedral C1-C2-C3-H ~180) is replaced by C4; further carbons are added as an sp3 chain.
For HEX, the C4-C5 and C5-C6 torsions are chosen from staggered rotamers by minimum steric clash against the
heavy atoms of the 2W8Q protein + transplanted NAD (crystal frame; md/WT/min.pdb is not in the bundle) and the
cluster itself. Pose construction for a QM starting point only, NOT evidence of binding or turnover.
usage: build_enal.py ACR_CLUSTER.xyz CRO|HEX OUT.xyz"""
import sys, itertools; sys.path.insert(0,'qm'); from common import *
inp,name,out=sys.argv[1:4]; at,meta=load(inp); L=list(meta['labels']); X=[x.copy() for s,x in at]; S=[s for s,x in at]
g=L.index; c1,c2,c3=g('ACR:C1'),g('ACR:C2'),g('ACR:C3')
def dih(a,b,c,d):
    b0=a-b; b1=c-b; b2=d-c; b1n=b1/np.linalg.norm(b1); v=b0-b0.dot(b1n)*b1n; w=b2-b2.dot(b1n)*b1n
    return np.degrees(np.arctan2(np.cross(b1n,v).dot(w),v.dot(w)))
h3=[i for i,l in enumerate(L) if l=='ACR:C3-H']; ht=max(h3,key=lambda i:abs(dih(X[c1],X[c2],X[c3],X[i])))
print('replacing C3-H %d (dihedral C1-C2-C3-H %.1f)'%(ht,dih(X[c1],X[c2],X[c3],X[ht])))
def place(a,b,c,r,ang,tor):
    """position of new atom d bonded to c with |cd|=r, angle bcd=ang, dihedral abcd=tor (NeRF)"""
    bc=c-b; bc/=np.linalg.norm(bc); n=np.cross(b-a,bc); n/=np.linalg.norm(n); m=np.cross(n,bc)
    ang,tor=np.radians(ang),np.radians(tor)
    d2=np.array([-r*np.cos(ang),r*np.sin(ang)*np.cos(tor),r*np.sin(ang)*np.sin(tor)])
    return c+d2[0]*bc+d2[1]*m+d2[2]*n
t0=dih(X[c1],X[c2],X[c3],X[ht]); c4=place(X[c1],X[c2],X[c3],1.50,124.0,t0)
env=[]
for fn in ('structures/2W8Q.pdb','structures/NAD_from_1O04_in_2W8Q_frame.pdb'):
    for l in open(fn):
        if l[:6] in('ATOM  ','HETATM') and l[17:20] not in('HOH','SSA','SIN','GOL','EDO') and l[76:78].strip()!='H' and not l[12:16].strip().startswith('H'):
            if fn.endswith('2W8Q.pdb') and l[21]!='A': continue
            env.append([float(l[30:38]),float(l[38:46]),float(l[46:54])])
env=np.array(env); env=env[np.linalg.norm(env-X[c3],axis=1)<15]
clus=np.array([X[i] for i in range(len(X)) if S[i]!='H' and not L[i].startswith('ACR')])
def clash(P): 
    P=np.array(P); d1=np.linalg.norm(P[:,None]-env[None],axis=2); d2=np.linalg.norm(P[:,None]-clus[None],axis=2)
    return (np.clip(3.4-d1,0,None)**2).sum()+(np.clip(3.4-d2,0,None)**2).sum(), min(d1.min(),d2.min())
new=[]  # (symbol,xyz,label)
if name=='CRO':
    heavy=[c4]; print('C4 clash %.2f min dist %.2f'%clash([c4]))
else:
    best=None
    for t1,t2 in itertools.product((60,180,300),repeat=2):
        c5=place(X[c2],X[c3],c4,1.53,112.5,t1); c6=place(X[c3],c4,c5,1.53,112.5,t2); sc=clash([c4,c5,c6])
        print('rotamer C2-C3-C4-C5 %d C3-C4-C5-C6 %d clash %.2f min %.2f'%(t1,t2,*sc))
        if best is None or sc[0]<best[0][0]: best=(sc,[c4,c5,c6],(t1,t2))
    heavy=best[1]; print('chosen',best[2],best[0])
lab={0:'C4',1:'C5',2:'C6'}
# replace ht by C4, add hydrogens
X[ht]=heavy[0]; S[ht]='C'; L[ht]=name+':C4'
chain=[X[c2],X[c3]]+heavy
for k in range(len(heavy)):
    a,b,c=chain[k],chain[k+1],chain[k+2]; nh=3 if k==len(heavy)-1 else 2
    nxt=chain[k+3] if k+3<len(chain) else None
    tors=[60,180,300] if nh==3 else None
    if nh==2:  # H's at +-120 from the next heavy atom torsion
        tn=dih(a,b,c,nxt); tors=[tn+120,tn-120]
    for t in tors: new.append(('H',place(a,b,c,1.09,109.5,t),f'{name}:{lab[k]}-H'))
L=[l.replace('ACR:',name+':') for l in L]
for k in range(1,len(heavy)): new.insert(0,('C',heavy[k],f'{name}:{lab[k]}'))
for s,x,l in new: S.append(s); X.append(x); L.append(l)
m=dict(meta); m['labels']=L; m['state']='thiolate/GluH'; m['built_from']=inp
for k in ('energy','converged','wall_s','freqs_cm1','imag_mode','zpe','gcorr_vib','n_imag','lowest','pose'): m.pop(k,None)
if name=='HEX': m['frozen']=sorted(meta['frozen']+[L.index('HEX:C6')]); m['pose']=dict(tail_rotamer=best[2],clash=float(best[0][0]),min_dist=float(best[0][1]))
P=np.array(X); d=np.linalg.norm(P[:,None]-P[None],axis=2)+np.eye(len(P))*9
print('min interatomic distance %.2f'%d.min(), 'natoms',len(P))
save(out,list(zip(S,P)),m,f'{name} built from {inp}')
