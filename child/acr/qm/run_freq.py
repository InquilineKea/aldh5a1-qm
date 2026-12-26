"""Partial-Hessian frequencies in a FRESH process (avoids T4 OOM after long optimisations).
Loads X.opt.xyz, SCF, frees the CuPy pool, analytic Hessian; on failure falls back to a finite-difference Hessian
from analytic gradients over the non-frozen atoms (central differences, 0.005 Bohr). Saves X(.opt->).hessian.npy (full 3N x 3N,
frozen-atom rows/cols zero for FD), updates the json with freqs, ZPE, Gcorr, n_imag and the normalised lowest mode.
usage: run_freq.py X.opt.xyz [--xc XC] [--fd]"""
import sys,argparse,time; sys.path.insert(0,'qm'); from common import *
ap=argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('--xc',default='b3lyp-d3bj'); ap.add_argument('--fd',action='store_true')
a=ap.parse_args(); at,meta=load(a.inp); tag=a.inp.replace('.opt.xyz','')
if meta.get('freqs_cm1') is not None and os.path.exists(tag+'.hessian.npy'): print('freq already done',a.inp); sys.exit()
t=time.time(); mf=make_mf(at,meta['charge'],a.xc,log=tag+'.freq.log'); e=float(mf.kernel()); free_gpu()
frozen=meta['frozen']; method='analytic (GPU4PySCF)'
def fd_hessian(mf):
    mol=mf.mol; n=mol.natm; act=[i for i in range(n) if i not in set(frozen)]; H=np.zeros((3*n,3*n)); h=0.005
    X0=mol.atom_coords(); g=mf.nuc_grad_method().as_scanner()
    for i in act:
        for k in range(3):
            gs=[]
            for s in (1,-1):
                X=X0.copy(); X[i,k]+=s*h; e1,g1=g(mol.set_geom_(X,unit='Bohr',inplace=False)); gs.append(np.asarray(g1).reshape(-1))
            H[3*i+k]=(gs[0]-gs[1])/(2*h)
    H=(H+H.T)/2
    # symmetrise only within active block (frozen rows unused)
    return H.reshape(n,3,n,3).transpose(0,2,1,3)
if a.fd: raise SystemExit('use without --fd; FD is the automatic fallback')
try:
    fr,H,info,mode,act=partial_hessian_freqs(mf,frozen,rawsave=tag+'.hessian.npy')
except Exception as ex:
    print('analytic Hessian failed:',repr(ex)[:300],'-> finite-difference fallback',flush=True); free_gpu(); method='finite-difference of analytic gradients (active atoms)'
    H4=fd_hessian(mf)
    class _H: 
        def kernel(self): return H4
    mf.Hessian=lambda: type('h',(),{'auxbasis_response':0,'kernel':lambda self: H4})()
    fr,H,info,mode,act=partial_hessian_freqs(mf,frozen)
np.save(tag+'.hessian.npy',H)
m=dict(meta); m.update(info); m['freqs_cm1']=[float(x) for x in fr]; m['hessian_method']=method; m['freq_scf_energy']=e
disp=np.zeros((len(at),3)); mass=np.repeat([elements.MASSES[mf.mol.atom_charge(i)] for i in act],3)
dv=(mode/np.sqrt(mass)).reshape(-1,3); dv/=np.linalg.norm(dv); disp[act]=dv; m['lowest_mode']=disp.tolist()
if info['n_imag']: m['imag_mode']=disp.tolist()
save(a.inp,at,m,f"{tag} E={m['energy']:.8f} nimag={info['n_imag']} lowest={info['lowest'][:2]}")
print('FREQ %s nimag %d lowest %s ZPE %.6f Gcorr %.6f method %s %ds'%(a.inp,info['n_imag'],np.round(info['lowest'],1),info['zpe'],info['gcorr_vib'],method,time.time()-t),flush=True)
