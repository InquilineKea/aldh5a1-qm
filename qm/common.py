"""Shared QM helpers (GPU4PySCF + geomeTRIC). All energies Hartree, geometries Angstrom."""
import json, os, time, numpy as np
from pyscf import gto
from pyscf.data import nist, elements
def load(xyz):
    with open(xyz) as f: L=f.read().split('\n')
    n=int(L[0]); at=[(l.split()[0],np.array(l.split()[1:4],float)) for l in L[2:2+n]]
    with open(xyz.replace('.xyz','.json')) as f: meta=json.load(f)
    return at,meta
def save(xyz,at,meta,comment=''):
    with open(xyz,'w') as f:
        f.write(f'{len(at)}\n{comment}\n')
        for s,x in at: f.write('%-2s %14.8f %14.8f %14.8f\n'%(s,*x))
    with open(xyz.replace('.xyz','.json'),'w') as f: json.dump(meta,f,indent=0)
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
def input_metadata(meta):
    keys = ('energy', 'converged', 'scf_converged', 'wall_s', 'freqs_cm1',
            'imag_mode', 'lowest_mode', 'n_imag', 'lowest', 'zpe', 'gcorr',
            'gcorr_vib', 'freq_wall_s', 'freq_scf_energy', 'freq_scf_converged',
            'n_negative_raw', 'imaginary_threshold_cm1', 'hessian_projection_source',
            'hessian_method',
            'ts_optimizer', 'ts_final_gmax', 'ts_final_grms', 'ts_steps',
            'scan', 'scan_coord_at_TS', 'distance_constraints', 'opt_convergence_set')
    return {k: v for k, v in meta.items() if k not in keys}

def optimize(at,meta,tag,xc='b3lyp-d3bj',basis='def2-svp',eps=4.0,sets=(),ts=False,hess=None,maxsteps=250,convergence=None):
    from pyscf.geomopt import geometric_solver
    mf=make_mf(at,meta['charge'],xc,basis,eps,log=tag+'.pyscf.log')
    cf=tag+'.constraints.txt'; write_constraints(cf,meta['frozen'],sets)
    criteria=convergence or ('GAU' if ts else 'GAU_LOOSE')
    p=dict(constraints=cf,prefix=tag,convergence_set=criteria,enforce=0.1 if sets else 0.0)
    if ts: p.update(transition=True,trust=0.05,tmax=0.1)
    if hess is not None: np.savetxt(tag+'.hess0.txt',hess); p['hessian']='file:'+tag+'.hess0.txt'
    t=time.time(); conv,mol=geometric_solver.kernel(mf,maxsteps=maxsteps,**p)
    at2=[(mol.atom_symbol(i),mol.atom_coords(unit='Ang')[i]) for i in range(mol.natm)]
    mf2=make_mf(at2,meta['charge'],xc,basis,eps,log=tag+'.final.log'); e=float(mf2.kernel())
    m=input_metadata(meta); m.update(energy=e,xc=xc,basis=basis,eps=eps,converged=bool(conv and mf2.converged),scf_converged=bool(mf2.converged),distance_constraints=[list(x) for x in sets],opt_convergence_set=criteria,wall_s=round(time.time()-t))
    save(tag+'.opt.xyz',at2,m,f'{tag} E={e:.8f} conv={conv}')
    return at2,m,mf2
def partial_hessian_freqs(mf,frozen,T=298.15,raw=None):
    """Analytic Hessian; frozen atoms removed (partial Hessian vibrational analysis). Returns freqs cm^-1 (neg = imaginary), ZPE, Gcorr (RRHO vib only, quasi-harmonic 100 cm^-1 floor)."""
    mol=mf.mol; h=mf.Hessian(); h.auxbasis_response=2
    try: H=h.kernel()
    except Exception:
        if raw and getattr(h,'de_solute',None) is not None: np.save(raw+'.solute_only.npy',h.de_solute.get())
        raise

    try: H=H.get()
    except AttributeError: pass
    n=mol.natm; H=H.transpose(0,2,1,3).reshape(3*n,3*n)
    if raw: np.save(raw,H)
    return analyze_hessian(H, mol, frozen, T)

def analyze_hessian(H, mol, frozen, T=298.15):
    """Partial-Hessian analysis of a saved full Cartesian Hessian (Eh/Bohr^2)."""
    n=mol.natm
    H=np.asarray(H)
    if H.shape != (3*n,3*n) or not np.isfinite(H).all():
        raise ValueError('Expected a finite full Cartesian Hessian')
    if len(set(frozen)) != len(frozen) or any(i<0 or i>=n for i in frozen):
        raise ValueError('Invalid frozen atom indices')
    if T <= 0 or not np.isfinite(T):
        raise ValueError('Temperature must be positive and finite')
    act=[i for i in range(n) if i not in set(frozen)]
    if not act:
        raise ValueError('At least one atom must remain active')
    ix=np.array([3*i+k for i in act for k in range(3)])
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
    return fr,H,dict(zpe=float(zpe),gcorr_vib=float(gcorr),n_imag=int((fr<-20).sum()),n_negative_raw=int((fr<0).sum()),imaginary_threshold_cm1=-20.0,lowest=[float(x) for x in fr[:4]]),v[:,0],act
def restart_frame(inp, traj, out):
    """Write the last complete frame of an interrupted optimiser trajectory as a new input.
    Frozen atoms are reset to the original input so that the matched boundary is kept."""
    at0, meta = load(inp); n = len(at0)
    with open(traj) as f:
        text = f.read()
    # A final line without its newline may be cut mid-number; never use it.
    L = [l for l in text.split('\n')[:None if text.endswith('\n') else -1] if l.strip()]
    k = len(L) // (n + 2)
    if not k: raise ValueError('no complete frame in ' + traj)
    rows = [l.split() for l in L[(k - 1) * (n + 2) + 2:k * (n + 2)]]
    if any(len(r) != 4 for r in rows) or [r[0] for r in rows] != [s for s, _ in at0]:
        raise ValueError('trajectory atoms do not match ' + inp)
    at = [(r[0], np.array(r[1:], float)) for r in rows]
    for i in meta['frozen']: at[i] = (at[i][0], at0[i][1].copy())
    meta = input_metadata(meta)
    meta['source'] = f"{meta.get('source', inp)}; restart from frame {k} of {traj}, frozen atoms reset to {inp}"
    save(out, at, meta, 'Restart frame, frozen atoms reset to matched boundary')
    return k
def free_gpu():
    try:
        import cupy; cupy.get_default_memory_pool().free_all_blocks(); cupy.get_default_pinned_memory_pool().free_all_blocks()
    except Exception: pass
