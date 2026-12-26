"""TS optimisation from a guess (full analytic Hessian at the guess) -> partial-Hessian frequencies -> +/- mode displaced relaxations (+freq).
Same procedure as the second half of run_scan_ts.py, restartable by stage.
usage: ts2.py GUESS.xyz TAG i j [--noirc] [--maxsteps N] [--irconly] [--nofreqends]"""
import sys,argparse,os; sys.path.insert(0,'qm'); from common import *
ap=argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('tag'); ap.add_argument('i',type=int); ap.add_argument('j',type=int)
ap.add_argument('--noirc',action='store_true'); ap.add_argument('--maxsteps',type=int,default=60); ap.add_argument('--nofreqends',action='store_true'); ap.add_argument('--amp',type=float,default=0.25)
a=ap.parse_args(); d=lambda g: float(np.linalg.norm(g[a.i][1]-g[a.j][1]))
if not os.path.exists(a.tag+'.TS.opt.xyz') or 'freqs_cm1' not in json.load(open(a.tag+'.TS.opt.json')):
    at,meta=load(a.inp); meta={k:v for k,v in meta.items() if k in('charge','frozen','labels','source','state')}
    mf=make_mf(at,meta['charge'],log=a.tag+'.h0.log'); mf.kernel(); fr,H,info,mode,act=partial_hessian_freqs(mf,[])
    np.save(a.tag+'.guess.hessian.npy',H); print('guess Hessian lowest',fr[:3],flush=True)
    at2,m,mf=optimize(at,meta,a.tag+'.TS',ts=True,hess=H,maxsteps=a.maxsteps)
    print('TSOPT %s E %.8f conv %s coord %.3f'%(a.tag,m['energy'],m['converged'],d(at2)),flush=True)
    fr,H,info,mode,act=partial_hessian_freqs(mf,meta['frozen']); m.update(info); m['freqs_cm1']=[float(x) for x in fr]; np.save(a.tag+'.TS.hessian.npy',H)
    disp=np.zeros((len(at2),3)); mass=np.repeat([elements.MASSES[mf.mol.atom_charge(i)] for i in act],3); dv=(mode/np.sqrt(mass)).reshape(-1,3); dv/=np.linalg.norm(dv); disp[act]=dv; m['imag_mode']=disp.tolist()
    m['scan_coord_at_TS']=d(at2)
    save(a.tag+'.TS.opt.xyz',at2,m,f"{a.tag} TS E={m['energy']:.8f} conv={m['converged']} nimag={info['n_imag']} imag={info['lowest'][0]:.1f}")
    print('TS %s E %.8f conv %s nimag %d lowest %s coord %.3f'%(a.tag,m['energy'],m['converged'],info['n_imag'],np.round(info['lowest'],1),d(at2)),flush=True)
    big=np.argsort(-np.linalg.norm(disp,axis=1))[:6]; print('mode largest atoms',[(meta['labels'][i],round(float(np.linalg.norm(disp[i])),2)) for i in big],flush=True)
at2,m=load(a.tag+'.TS.opt.xyz'); meta={k:v for k,v in m.items() if k in('charge','frozen','labels','source','state')}; disp=np.array(m['imag_mode'])
if not a.noirc:
    for sgn,nm in ((1,'fwd'),(-1,'rev')):
        if os.path.exists(f'{a.tag}.{nm}.opt.xyz'): continue
        g=[(s,x+sgn*a.amp*disp[i]) for i,(s,x) in enumerate(at2)]
        g2,mm,mf2=optimize(g,meta,f'{a.tag}.{nm}',maxsteps=150)
        if not a.nofreqends:
            fr,H,info,_,_=partial_hessian_freqs(mf2,meta['frozen']); mm.update(info); mm['freqs_cm1']=[float(x) for x in fr]; np.save(f'{a.tag}.{nm}.hessian.npy',H)
        save(f'{a.tag}.{nm}.opt.xyz',g2,mm,f"{a.tag} {nm} E={mm['energy']:.8f} conv={mm['converged']} nimag={mm.get('n_imag')}")
        print('END %s %s E %.8f conv %s coord %.3f dE(TS-end) %.2f nimag %s'%(a.tag,nm,mm['energy'],mm['converged'],d(g2),(m['energy']-mm['energy'])*627.509,mm.get('n_imag')),flush=True)
