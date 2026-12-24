"""Shared QM helpers (GPU4PySCF + geomeTRIC). All energies Hartree, geometries Angstrom."""
import json, os, time, numpy as np
from pyscf import gto
from pyscf.data import nist, elements
def load(xyz):
    L=open(xyz).read().split('\n'); n=int(L[0]); at=[(l.split()[0],np.array(l.split()[1:4],float)) for l in L[2:2+n]]
    meta=json.load(open(xyz.replace('.xyz','.json')))
    return at,meta
def save(xyz,at,meta,comment=''):
    with open(xyz,'w') as f:
        f.write(f'{len(at)}\n{comment}\n')
        for s,x in at: f.write('%-2s %14.8f %14.8f %14.8f\n'%(s,*x))
    json.dump(meta,open(xyz.replace('.xyz','.json'),'w'),indent=0)
def idx(meta,lab): return meta['labels'].index(lab)
def make_mf(at,charge,xc='b3lyp-d3bj',basis='def2-svp',eps=4.0,spin=0,verbose=3,log=None,df=None):
    if df is None: df=len(at)<90
    if os.environ.get('QM_CPU'): from pyscf.dft import rks, uks
    else: from gpu4pyscf.dft import rks, uks
    mol=gto.M(atom=[(s,tuple(x)) for s,x in at],basis=basis,charge=charge,spin=spin,verbose=verbose,output=log)
    mf=(uks.UKS if spin else rks.RKS)(mol,xc=xc)
    if df: mf=mf.density_fit()
    mf.grids.atom_grid=(75,302) if basis=='def2-svp' else (99,590)
    if eps: mf=mf.PCM(); mf.with_solvent.method='C-PCM'; mf.with_solvent.eps=eps
    mf.conv_tol=1e-8; mf.max_cycle=150
    return mf
def write_constraints(fn,frozen,sets=(),scan=()):
    with open(fn,'w') as f:
        if frozen:
            f.write('$freeze\n'); [f.write(f'xyz {i+1}\n') for i in frozen]
        if sets:
            f.write('$set\n'); [f.write(('distance %d %d %.4f\n'%(i+1,j+1,d))) for i,j,d in sets]
def resume_geometry(at,tag):
    """if an interrupted run left TAG_optim.xyz (and no TAG.opt.xyz), archive its files as TAG.partN.* and restart from its last frame"""
    import glob,shutil
    tr=tag+'_optim.xyz'
    if not os.path.exists(tr) or os.path.exists(tag+'.opt.xyz'): return at
    T=open(tr).read().split('\n'); n=int(T[0]); nf=(len([l for l in T if l.strip()]))//(n+2)
    if nf<1: return at
    k=(nf-1)*(n+2); last=[(l.split()[0],np.array(l.split()[1:4],float)) for l in T[k+2:k+2+n]]
    p=1
    while glob.glob(f'{tag}.part{p}.*'): p+=1
    for f in (tr,tag+'.log',tag+'.pyscf.log'):
        if os.path.exists(f): shutil.move(f,f'{tag}.part{p}.'+os.path.basename(f)[len(os.path.basename(tag))+1:])
    print(f'RESUME {tag}: restarting from frame {nf-1} of interrupted run (archived as part{p})',flush=True)
    return last
def free_gpu():
    try:
        import cupy; cupy.get_default_memory_pool().free_all_blocks(); cupy.get_default_pinned_memory_pool().free_all_blocks()
    except Exception: pass
def optimize(at,meta,tag,xc='b3lyp-d3bj',basis='def2-svp',eps=4.0,sets=(),ts=False,hess=None,maxsteps=250):
    from pyscf.geomopt import geometric_solver
    at=resume_geometry(at,tag)
    mf=make_mf(at,meta['charge'],xc,basis,eps,log=tag+'.pyscf.log')
    cf=tag+'.constraints.txt'; write_constraints(cf,meta['frozen'],sets)
    p=dict(constraints=cf,prefix=tag,convergence_set='GAU_LOOSE' if not ts else 'GAU',enforce=0.1 if sets else 0.0)
    # minima/scan points: GAU_LOOSE gradient criteria, but energy 1e-5 Eh and displacement 1.2e-2/2.4e-2 A, because the
    # frozen-truncation cluster has very soft side-chain/ligand rotations that otherwise creep for 100+ steps at 1e-5 Eh/step
    if not ts: p.update(convergence_energy=1e-5,convergence_drms=1.2e-2,convergence_dmax=2.4e-2)
    if ts: p.update(transition=True,trust=0.05,tmax=0.1)
    if hess is not None:
        np.savetxt(tag+'.hess0.txt',hess); p['hessian']='file:'+tag+'.hess0.txt'
        geometric_solver._make_hessian=lambda g,opt,tmp: opt   # use the precomputed Hessian; PySCF would otherwise recompute and overwrite it
    t=time.time(); conv,mol=geometric_solver.kernel(mf,maxsteps=maxsteps,**p)
    at2=[(mol.atom_symbol(i),mol.atom_coords(unit='Ang')[i]) for i in range(mol.natm)]
    mf2=make_mf(at2,meta['charge'],xc,basis,eps,log=tag+'.final.log'); e=float(mf2.kernel())
    m=dict(meta); m.update(energy=e,xc=xc,basis=basis,eps=eps,converged=bool(conv),wall_s=round(time.time()-t))
    save(tag+'.opt.xyz',at2,m,f'{tag} E={e:.8f} conv={conv}')
    return at2,m,mf2
def partial_hessian_freqs(mf,frozen,T=298.15,rawsave=None):
    """Analytic Hessian; frozen atoms removed (partial Hessian vibrational analysis). Returns freqs cm^-1 (neg = imaginary), ZPE, Gcorr (RRHO vib only, quasi-harmonic 100 cm^-1 floor)."""
    mol=mf.mol; h=mf.Hessian(); h.auxbasis_response=2; H=h.kernel(); 
    try: H=H.get()
    except AttributeError: pass
    n=mol.natm; H=H.transpose(0,2,1,3).reshape(3*n,3*n)
    if rawsave: np.save(rawsave,H)  # keep the expensive Hessian even if the analysis below fails
    act=[i for i in range(n) if i not in set(frozen)]; ix=np.array([3*i+k for i in act for k in range(3)])
    m=np.repeat([elements.MASSES[mol.atom_charge(i)] for i in act],3)
    Hm=H[np.ix_(ix,ix)]/np.sqrt(np.outer(m,m)); w,v=np.linalg.eigh((Hm+Hm.T)/2)
    au2cm=np.sqrt(nist.HARTREE2J/(nist.ATOMIC_MASS*nist.BOHR_SI**2))/(2*np.pi*nist.LIGHT_SPEED_SI*100)
    fr=np.sign(w)*np.sqrt(abs(w))*au2cm
    if not frozen: fr=fr[np.argsort(abs(fr))][6:]; fr=np.sort(fr)
    real=fr[fr>0]; kT=nist.BOLTZMANN*T; hc=nist.PLANCK*nist.LIGHT_SPEED_SI*100
    zpe=0.5*real.sum()*hc/nist.HARTREE2J
    q=np.maximum(real,100.0)*hc/kT
    svib=nist.BOLTZMANN*np.sum(q/(np.exp(q)-1)-np.log(1-np.exp(-q))); evib=kT*np.sum(q/(np.exp(q)-1))
    gcorr=zpe+(evib-T*svib)/nist.HARTREE2J
    return fr,H,dict(zpe=float(zpe),gcorr_vib=float(gcorr),n_imag=int((fr<-20).sum()),lowest=[float(x) for x in fr[:4]]),v[:,0],act
