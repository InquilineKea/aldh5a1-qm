"""QM-region sensitivity: embed small-cluster (S) stationary points into the M/L cluster environments carved from the same frame (md/WT/min.pdb).
Core atoms (all S atoms except link-H caps) take S coordinates; S protonation state (Cys340 thiolate, Glu306-OE2-H) replaces M/L (neutral Cys, Glu-).
Environment-only atoms are relaxed once with GFN2-xTB around the S reference state (core + M/L frozen atoms fixed), then the SAME environment is used for
every state, so the S->M->L change in reaction energy is a fixed-core-geometry QM-region effect. usage: s03_embed.py M|L REF.opt.xyz OUTDIR STATE.opt.xyz..."""
import sys,collections; sys.path.insert(0,'qm'); from common import *; from xtbtools import xtb
size,ref,out,states=sys.argv[1],sys.argv[2],sys.argv[3],sys.argv[4:]
big,bm=load(f'qm/WT_xtal_{size}.xyz'); BL=bm['labels']
def occ(labels):
    c=collections.Counter(); r=[]
    for l in labels: c[l]+=1; r.append((l,c[l]))
    return r
def embed(sxyz):
    at,sm=load(sxyz); SL=occ(sm['labels']); smap={k:i for i,k in enumerate(SL)}
    new=[];lab=[];core=[]
    for i,k in enumerate(occ(BL)):
        if k[0]=='CYS340:SG-H': continue
        if k in smap and not k[0].endswith('-cap'): new.append(at[smap[k]]); core.append(len(new)-1)
        else: new.append(big[i])
        lab.append(k[0])
        if k[0]=='GLU306:OE2':
            j=smap[('GLU306:OE2-H',1)]; new.append(at[j]); lab.append('GLU306:OE2-H'); core.append(len(new)-1)
    missing=[k for k in SL if not k[0].endswith('-cap') and k[0] not in lab]
    assert not missing,missing
    return new,lab,core,sm
os.makedirs(out,exist_ok=True)
at,lab,core,sm=embed(ref)
fz=sorted(set(core)|{lab.index(BL[i]) if BL[i]!='CYS340:SG-H' else -1 for i in bm['frozen']}-{-1})
X=np.array([x for s,x in at]); env=[i for i in range(len(at)) if i not in core]
d=np.linalg.norm(X[env][:,None]-X[core][None],axis=2); k=np.unravel_index(d.argmin(),d.shape)
print(size,'atoms',len(at),'core',len(core),'env',len(env),'closest env-core %.2f'%d.min(),lab[env[k[0]]],lab[core[k[1]]],flush=True)
q=bm['charge']
rel,e=xtb(at,q,fz,f'{out}/env_{size}',nproc=4)
Xr=np.array([x for s,x in rel]); print('env relax xTB E',e,'max env shift %.2f'%np.abs(Xr-X).max(),flush=True)
for s in [ref]+states:
    a,l2,c2,m2=embed(s); assert l2==lab
    a=[(a[i][0],rel[i][1]) if i in env else a[i] for i in range(len(a))]
    meta=dict(charge=q,frozen=fz,labels=lab,source=f'{s} core embedded in qm/WT_xtal_{size} environment (xTB-relaxed around {ref}, shared by all states)',state=m2.get('state'),core=core)
    tag=os.path.basename(s).replace('.opt.xyz','')
    save(f'{out}/{tag}_{size}.xyz',a,meta,f'{tag} embedded {size}'); print('wrote',f'{out}/{tag}_{size}.xyz',flush=True)
