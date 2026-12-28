"""Relaxed scan along one distance -> highest point -> Hessian -> TS optimisation -> frequencies -> +/- mode relaxations.
usage: run_scan_ts.py IN.xyz TAG i j v1,v2,... [--keep i j d]... [--noirc]   (0-based atom indices)"""
import sys,argparse,copy; sys.path.insert(0,'qm'); from common import *
ap=argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('tag'); ap.add_argument('i',type=int); ap.add_argument('j',type=int); ap.add_argument('vals')
ap.add_argument('--keep',nargs=3,action='append',default=[]); ap.add_argument('--noirc',action='store_true'); ap.add_argument('--scanonly',action='store_true'); ap.add_argument('--xc',default='b3lyp-d3bj'); ap.add_argument('--charge',type=int); ap.add_argument('--start',type=int,default=0,help='reuse completed scan points below this index from disk')
a=ap.parse_args(); at,meta=load(a.inp)
if a.charge is not None: meta['charge']=a.charge
keep=[(int(i),int(j),float(d)) for i,j,d in a.keep]; res=[]
for k,v in enumerate(float(x) for x in a.vals.split(',')):
    if k<a.start:
        at,m=load(f'{a.tag}.scan{k:02d}.opt.xyz')
        if m.get('xc')!=a.xc or m.get('charge')!=meta['charge'] or m.get('distance_constraints')!=[list(x) for x in [(a.i,a.j,v)]+keep]: sys.exit(f'Scan point {k} was computed with a different method, charge or constraints')
        if m.get('converged') is not True or abs(float(np.linalg.norm(at[a.i][1]-at[a.j][1]))-v)>0.02: sys.exit(f'Cannot reuse scan point {k}')
        res.append((v,m['energy'],at)); print('SCAN %s %.3f %.8f %7.2f (reused)'%(a.tag,v,m['energy'],(m['energy']-res[0][1])*627.509),flush=True); continue
    at,m,mf=optimize(at,meta,f'{a.tag}.scan{k:02d}',xc=a.xc,sets=[(a.i,a.j,v)]+keep,maxsteps=60); res.append((v,m['energy'],at))
    print('SCAN %s %.3f %.8f %7.2f'%(a.tag,v,m['energy'],(m['energy']-res[0][1])*627.509),flush=True)
E=[r[1] for r in res]; k=int(np.argmax(E))
if k in (0,len(E)-1): print('NO INTERIOR MAXIMUM along scan; stopping',flush=True); sys.exit()
if a.scanonly: print('SCAN MAX at point',k,'(scan only; validate with ts_pipe.sh)',flush=True); sys.exit()
at=res[k][2]; mf=make_mf(at,meta['charge'],a.xc,log=a.tag+'.h0.log'); mf.kernel(); fr,H,info,mode,act=partial_hessian_freqs(mf,[])
print('guess Hessian lowest',fr[:3],flush=True)
at2,m,mf=optimize(at,meta,a.tag+'.TS',xc=a.xc,ts=True,hess=H,maxsteps=80)
fr,H,info,mode,act=partial_hessian_freqs(mf,meta['frozen']); m.update(info); m['freqs_cm1']=[float(x) for x in fr]; np.save(a.tag+'.TS.hessian.npy',H)
disp=np.zeros((len(at2),3)); mass=np.repeat([elements.MASSES[mf.mol.atom_charge(i)] for i in act],3); dv=(mode/np.sqrt(mass)).reshape(-1,3); dv/=np.linalg.norm(dv); disp[act]=dv; m['imag_mode']=disp.tolist()
d=lambda g: float(np.linalg.norm(g[a.i][1]-g[a.j][1])); m['scan_coord_at_TS']=d(at2)
save(a.tag+'.TS.opt.xyz',at2,m,f"{a.tag} TS E={m['energy']:.8f} nimag={info['n_imag']} imag={info['lowest'][0]:.1f}")
print('TS %s E %.8f conv %s nimag %d lowest %s coord %.3f'%(a.tag,m['energy'],m['converged'],info['n_imag'],np.round(info['lowest'],1),d(at2)),flush=True)
if not a.noirc:
    for sgn,nm in ((1,'fwd'),(-1,'rev')):
        g=[(s,x+sgn*0.25*disp[i]) for i,(s,x) in enumerate(at2)]
        g2,mm,mf2=optimize(g,meta,f'{a.tag}.{nm}',xc=a.xc,maxsteps=150)
        fr,H,info,_,_=partial_hessian_freqs(mf2,meta['frozen']); mm.update(info); mm['freqs_cm1']=[float(x) for x in fr]
        save(f'{a.tag}.{nm}.opt.xyz',g2,mm,f"{a.tag} {nm} E={mm['energy']:.8f} nimag={info['n_imag']}")
        print('END %s %s E %.8f coord %.3f dE(TS-end) %.2f nimag %d'%(a.tag,nm,mm['energy'],d(g2),(m['energy']-mm['energy'])*627.509,info['n_imag']),flush=True)
