"""Structure editing helpers for the Cys340-X-Cys342 loop models (run from bundle root).
usage: build.py OP IN.xyz OUT.xyz [args]
 OP: addH (2 HG onto a disulfide) | delH 340|342|both (remove HG; charge -= n) | soh 340|342 (HG -> O-H) | ssme 340|342 (HG -> S-CH3)
     relax (frozen := terminal caps only) | free (frozen := none) | addfrag NAME anchorS behindS dist (place OH-/CH3S- in line: behindS-anchorS...X)
     water iO n (add n waters H-bonded to atom index iO) | copy
Charges and labels in the json are updated; frozen indices are remapped."""
import sys, json, numpy as np
sys.path.insert(0,'qm'); from common import load, save
def unit(v): return v/np.linalg.norm(v)
def perp(v):
    a=np.cross(v,[1,0,0]);
    if np.linalg.norm(a)<0.3: a=np.cross(v,[0,1,0])
    return unit(a)
def L(meta,name): return meta['labels'].index(name)
def remove(at,meta,ids):
    ids=set(ids); mp={}; at2=[]; lab=[]
    for i,(a,l) in enumerate(zip(at,meta['labels'])):
        if i in ids: continue
        mp[i]=len(at2); at2.append(a); lab.append(l)
    meta=dict(meta); meta['labels']=lab; meta['frozen']=sorted(mp[i] for i in meta['frozen'] if i in mp)
    return at2,meta
def add(at,meta,sym,x,lab): at.append((sym,np.array(x))); meta['labels'].append(lab)
def methyl(at,meta,C,prev,tag):
    ax=unit(C-prev); p=perp(ax)
    for k in range(3):
        ang=2*np.pi*k/3; d=np.cos(np.radians(70.5))*ax+np.sin(np.radians(70.5))*(np.cos(ang)*p+np.sin(ang)*np.cross(ax,p))
        add(at,meta,'H',C+1.09*d,f'{tag}:H{k+1}')
op,inp,out=sys.argv[1:4]; arg=sys.argv[4:]; at,meta=load(inp); at=[(s,np.array(x)) for s,x in at]
meta={k:meta[k] for k in ('charge','frozen','labels','source')}; meta['labels']=list(meta['labels'])
X=lambda n: at[L(meta,n)][1]
if op=='addH':
    for r,o in (('340','342'),('342','340')):
        S=X(f'CYS{r}:SG'); c=unit(S-X(f'CYS{r}:CB')); u=unit(S-X(f'CYS{o}:SG')); u=unit(u-(u@c)*c); d=unit(u+0.1*c)
        add(at,meta,'H',S+1.35*d,f'CYS{r}:HG')
elif op=='delH':
    rs=['340','342'] if arg[0]=='both' else [arg[0]]
    at,meta=remove(at,meta,[L(meta,f'CYS{r}:HG') for r in rs]); meta['charge']-=len(rs)
elif op in('soh','ssme'):
    r=arg[0]; S=X(f'CYS{r}:SG'); d=unit(X(f'CYS{r}:HG')-S); c=unit(S-X(f'CYS{r}:CB')); p=unit(np.cross(d,c))
    at,meta=remove(at,meta,[L(meta,f'CYS{r}:HG')])
    if op=='soh':
        O=S+1.69*d; add(at,meta,'O',O,f'CYS{r}:OD'); add(at,meta,'H',O+0.97*unit(0.3*d+p),f'CYS{r}:HD')
    else:
        S2=S+2.06*d; C=S2+1.82*unit(0.2*d+p); add(at,meta,'S',S2,'MES:S'); add(at,meta,'C',C,'MES:C'); methyl(at,meta,C,S2,'MES')
elif op=='relax': meta['frozen']=[i for i in meta['frozen'] if not meta['labels'][i].startswith(('CYS','VAL'))]
elif op=='free': meta['frozen']=[]
elif op=='addfrag':
    nm,a,b,dist=arg[0],arg[1],arg[2],float(arg[3]); A=X(f'CYS{a}:SG'); d0=unit(A-X(f'CYS{b}:SG')); X0=np.array([x for s_,x in at])
    rng=np.random.default_rng(0); clear=lambda P: np.linalg.norm(X0-P,axis=1).min()
    # nucleophile S/O: best-clearance position within a 35 degree cone about the in-line (backside) direction
    cand=[d0]+[v for v in (unit(rng.normal(size=3)) for _ in range(4000)) if v@d0>np.cos(np.radians(35))]
    d=max(cand,key=lambda v: clear(A+dist*v)-0.5*(1-v@d0)); P=A+dist*d; print('fragment S/O clearance %.2f A, angle off in-line %.1f deg'%(clear(P),np.degrees(np.arccos(min(1,d@d0)))))
    if nm=='OH': add(at,meta,'O',P,'HYD:O'); add(at,meta,'H',P+0.97*max((unit(rng.normal(size=3)) for _ in range(500)),key=lambda v: clear(P+0.97*v)),'HYD:H')
    elif nm=='MES':
        c=max((v for v in (unit(rng.normal(size=3)) for _ in range(4000)) if abs(np.degrees(np.arccos(-(v@d)))-100)<25),key=lambda v: clear(P+1.83*v)); C=P+1.83*c
        add(at,meta,'S',P,'MES:S'); add(at,meta,'C',C,'MES:C'); methyl(at,meta,C,P,'MES'); print('methyl C clearance %.2f'%clear(C))
    meta['charge']-=1
elif op=='water':
    i=int(arg[0]) if arg[0].isdigit() else L(meta,arg[0]); n=int(arg[1]); O0=at[i][1]
    rng=np.random.default_rng(1)
    for k in range(n):
        X0=np.array([x for j,(s_,x) in enumerate(at) if j!=i]); clear=lambda P: np.linalg.norm(X0-P,axis=1).min()
        d=max((unit(rng.normal(size=3)) for _ in range(6000)),key=lambda v: clear(O0+2.75*v)); Ow=O0+2.75*d
        h2=max((v for v in (unit(rng.normal(size=3)) for _ in range(3000)) if abs(np.degrees(np.arccos(-(v@d)))-104.5)<6),key=lambda v: clear(Ow+0.97*v))
        print('water %d clearance %.2f A'%(k+1,clear(Ow))); add(at,meta,'O',Ow,f'WAT{k+1}:O'); add(at,meta,'H',Ow-0.98*d,f'WAT{k+1}:H1'); add(at,meta,'H',Ow+0.97*h2,f'WAT{k+1}:H2')
elif op!='copy': raise SystemExit('unknown op')
mind=min(np.linalg.norm(at[i][1]-at[j][1]) for i in range(len(at)) for j in range(i))
save(out,at,meta,f'{op} {" ".join(arg)} from {inp}'); print(out,len(at),'atoms charge',meta['charge'],'frozen',meta['frozen'],'min dist %.2f'%mind)
