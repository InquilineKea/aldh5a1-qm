"""Staged TS search, one stage per fresh process (same protocol as qm/run_scan_ts.py, split so that every Hessian runs in a new process).
usage: tsstep.py scan IN.xyz TAG labA labB v1,v2,...   relaxed scan of |A-B|, writes TAG.scanNN.*, TAG.scan.txt and, if an interior maximum exists, TAG.guess.xyz
       tsstep.py hess TAG      full Hessian at TAG.guess.xyz -> TAG.guess.hess.npy
       tsstep.py opt TAG       TS optimisation from TAG.guess.xyz with that Hessian -> TAG.TS.opt.xyz
       tsstep.py disp TAG      after frequencies on TAG.TS: write TAG.fwd.xyz / TAG.rev.xyz displaced +/-0.25 A along the imaginary mode"""
import sys; sys.path.insert(0,'qm'); from common import *
op,a=sys.argv[1],sys.argv[2:]
clean=lambda m:{k:m[k] for k in ('charge','frozen','labels','source') if k in m}
if op=='scan':
    inp,tag,la,lb,vals=a; at,meta=load(inp); meta=clean(meta); i,j=meta['labels'].index(la),meta['labels'].index(lb); res=[]
    for k,v in enumerate(float(x) for x in vals.split(',')):
        if os.path.exists(f'{tag}.scan{k:02d}.opt.xyz'):
            at,m=load(f'{tag}.scan{k:02d}.opt.xyz'); res.append((v,m['energy'],at,m['converged'])); continue   # resume after an interruption
        at,m,mf=optimize(at,meta,f'{tag}.scan{k:02d}',sets=[(i,j,v)],maxsteps=60); res.append((v,m['energy'],at,m['converged']))
        open(tag+'.scan.txt','a').write('%.3f %.8f %.2f conv=%s\n'%(v,m['energy'],(m['energy']-res[0][1])*627.509,m['converged'])); print('SCAN',tag,v,m['energy'],flush=True)
    E=[r[1] for r in res]; k=int(np.argmax(E))
    if k in (0,len(E)-1): print('NO INTERIOR MAXIMUM',tag,flush=True); open(tag+'.scan.txt','a').write('NO INTERIOR MAXIMUM\n'); sys.exit(3)
    meta['scan_pair']=[i,j]; save(tag+'.guess.xyz',res[k][2],meta,f'{tag} scan maximum at {res[k][0]} (NOT a TS)'); open(tag+'.scan.txt','a').write('scan maximum at %.3f (not a TS)\n'%res[k][0])
elif op=='hess':
    tag=a[0]; at,meta=load(tag+'.guess.xyz'); mf=make_mf(at,meta['charge'],log=tag+'.h0.log'); mf.kernel(); fr,H,info,mode,act=partial_hessian_freqs(mf,[]); np.save(tag+'.guess.hess.npy',H); print('guess Hessian lowest',fr[:3],flush=True)
elif op=='opt':   # own P-RFO in the active-atom Cartesians (geomeTRIC TS search does not accept frozen atoms)
    sys.path.insert(0,'redox'); import prfo, time
    tag=a[0]; at,meta=load(tag+'.guess.xyz'); Hf=np.load(tag+'.guess.hess.npy'); t0=time.time()
    if os.path.exists(tag+'.TS.last.xyz'): at=load(tag+'.TS.last.xyz')[0]; Hf=np.load(tag+'.TS.lastH.npy') if os.path.exists(tag+'.TS.lastH.npy') else Hf   # resume
    n=len(at); act=[k for k in range(n) if k not in set(meta['frozen'])]; ix=np.array([3*k+c for k in act for c in range(3)])
    mf=make_mf(at,meta['charge'],log=tag+'.TS.pyscf.log'); sc=mf.nuc_grad_method().as_scanner(); mol=mf.mol; X=mol.atom_coords().copy()
    def fun(x):
        Y=X.copy(); Y.reshape(-1)[ix]=x; e,g=sc(mol.set_geom_(Y,unit='Bohr',inplace=False)); g=np.asarray(g.get() if hasattr(g,'get') else g)
        save(tag+'.TS.last.xyz',[(s,y*nist.BOHR) for (s,_),y in zip(at,Y)],meta,'last P-RFO geometry'); return float(e),g.reshape(-1)[ix]
    lg=lambda m:(print(m,flush=True),open(tag+'.TS.prfo.log','a').write(m+'\n'))
    i,j=meta['scan_pair']; v0=np.zeros((n,3)); u=X[i]-X[j]; u/=np.linalg.norm(u); v0[i]=u; v0[j]=-u; v0=v0.reshape(-1)[ix]; v0/=np.linalg.norm(v0)   # follow the Hessian mode that overlaps most with the scanned distance
    if os.environ.get('PRFO_LOWEST'): v0=None
    x,E,conv,hist=prfo.run(fun,X.reshape(-1)[ix],Hf[np.ix_(ix,ix)] if Hf.shape[0]==3*n else Hf,maxsteps=int(a[1]) if len(a)>1 else 80,log=lg,v0=v0)
    Y=X.copy(); Y.reshape(-1)[ix]=x; at2=[(s,y*nist.BOHR) for (s,_),y in zip(at,Y)]; m=dict(meta); m.update(energy=E,xc='b3lyp-d3bj',basis='def2-svp',eps=4.0,converged=bool(conv),wall_s=round(time.time()-t0),optimizer='redox/prfo.py')
    save(tag+'.TS.opt.xyz',at2,m,f'{tag} P-RFO E={E:.8f} conv={conv}')
    i,j=meta['scan_pair']; print('TSOPT',tag,E,conv,'coord %.3f'%np.linalg.norm(at2[i][1]-at2[j][1]),flush=True)
elif op=='disp':
    tag=a[0]; at,meta=load(tag+'.TS.opt.xyz'); act=[i for i in range(len(at)) if i not in set(meta['frozen'])]
    mass=np.repeat([elements.MASSES[gto.charge(at[i][0])] for i in act],3); dv=(np.array(meta['imag_mode'])/np.sqrt(mass)).reshape(-1,3); dv/=np.linalg.norm(dv); disp=np.zeros((len(at),3)); disp[act]=dv
    for sgn,nm in ((1,'fwd'),(-1,'rev')): save(f'{tag}.{nm}.xyz',[(s,x+sgn*0.25*disp[i]) for i,(s,x) in enumerate(at)],clean(meta),f'{tag} TS displaced {sgn:+d}*0.25 A along imaginary mode')
