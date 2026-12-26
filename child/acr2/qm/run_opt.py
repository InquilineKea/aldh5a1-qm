"""usage: run_opt.py IN.xyz TAG [--set i j d ...] [--ts] [--freq] [--charge q] [--xc XC]
Constrained/frozen-atom optimization (geomeTRIC + GPU4PySCF), optional TS search and partial-Hessian frequencies."""
import sys,argparse; sys.path.insert(0,'qm'); from common import *
ap=argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('tag'); ap.add_argument('--set',nargs=3,action='append',default=[])
ap.add_argument('--ts',action='store_true'); ap.add_argument('--freq',action='store_true'); ap.add_argument('--charge',type=int); ap.add_argument('--xc',default='b3lyp-d3bj'); ap.add_argument('--maxsteps',type=int,default=200); ap.add_argument('--hess',help='.npy full Cartesian Hessian (Hartree/Bohr^2, natm x natm x 3 x 3 or 3N x 3N) for --ts')
a=ap.parse_args(); at,meta=load(a.inp)
if a.charge is not None: meta['charge']=a.charge
sets=[(int(i),int(j),float(d)) for i,j,d in a.set]; hess=None
if a.ts and a.hess:
    hess=np.load(a.hess); n=len(at); hess=hess.reshape(n,n,3,3).transpose(0,2,1,3).reshape(3*n,3*n) if hess.ndim==4 else hess
elif a.ts:
    mf=make_mf(at,meta['charge'],a.xc,log=a.tag+'.h0.log'); mf.kernel()
    fr,H,info,mode,act=partial_hessian_freqs(mf,[]); print('initial Hessian lowest',fr[:3],flush=True)
    # geomeTRIC needs full Cartesian Hessian
    hess=H
at2,m,mf=optimize(at,meta,a.tag,xc=a.xc,sets=sets,ts=a.ts,hess=hess,maxsteps=a.maxsteps)
print(a.tag,'E',m['energy'],'conv',m['converged'],'wall',m['wall_s'],flush=True)
if a.freq:  # prefer qm/run_freq.py in a fresh process (T4 memory)
    fr,H,info,mode,act=partial_hessian_freqs(mf,meta['frozen']); m.update(info); m['freqs_cm1']=[float(x) for x in fr]
    np.save(a.tag+'.hessian.npy',H)
    if info['n_imag']: 
        disp=np.zeros((len(at2),3)); mass=np.repeat([elements.MASSES[mf.mol.atom_charge(i)] for i in act],3)
        dv=(mode/np.sqrt(mass)).reshape(-1,3); dv/=abs(dv).max(); disp[act]=dv; m['imag_mode']=disp.tolist()
    save(a.tag+'.opt.xyz',at2,m,f"{a.tag} E={m['energy']:.8f} nimag={info['n_imag']} lowest={info['lowest'][:2]}")
    print(a.tag,'freq lowest',info['lowest'],'nimag',info['n_imag'],'ZPE',info['zpe'],flush=True)
