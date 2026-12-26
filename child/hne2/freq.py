"""Partial-Hessian frequencies in a fresh process. usage: freq.py TAG   (reads TAG.opt.xyz/json, updates them, writes TAG.hessian.npy)"""
import sys; sys.path.insert(0,'qm'); from common import *
tag=sys.argv[1]; at,m=load(tag+'.opt.xyz'); mf=make_mf(at,m['charge'],m.get('xc','b3lyp-d3bj'),log=tag+'.freq.log'); e=float(mf.kernel())
try:
    import cupy; cupy.get_default_memory_pool().free_all_blocks()
except Exception: pass
# analytic DF Hessian ran out of T4 memory with default batching (cupy-einsum temporaries are not counted): shrink the memory estimate it batches on
import gpu4pyscf.df.hessian.rhf as _dh, gpu4pyscf.hessian.rhf as _h0, gpu4pyscf.hessian.rks as _h1
_frac=float(os.environ.get('HESS_MEMFRAC',0.35))
for _m in (_dh,_h0,_h1):
    if hasattr(_m,'get_avail_mem'):
        _o=_m.get_avail_mem; _m.get_avail_mem=(lambda o: (lambda *a,**k: int(o(*a,**k)*_frac)))(_o)
fr,H,info,mode,act=partial_hessian_freqs(mf,m['frozen']); m.update(info); m['freqs_cm1']=[float(x) for x in fr]; m['energy_freqjob']=e; m['hessian_method']='analytic (GPU4PySCF), fresh process'
np.save(tag+'.hessian.npy',H)
disp=np.zeros((len(at),3)); mass=np.repeat([elements.MASSES[mf.mol.atom_charge(i)] for i in act],3); dv=(mode/np.sqrt(mass)).reshape(-1,3); dv/=np.linalg.norm(dv); disp[act]=dv; m['lowest_mode']=disp.tolist()
save(tag+'.opt.xyz',at,m,f"{tag} E={m['energy']:.8f} conv={m.get('converged')} nimag={info['n_imag']} lowest={info['lowest'][:2]}")
big=np.argsort(-np.linalg.norm(disp,axis=1))[:6]
print('FREQ',tag,'E',e,'nimag',info['n_imag'],'lowest',np.round(info['lowest'],1),'ZPE',info['zpe'],'Gvib',info['gcorr_vib'],'lowest-mode atoms',[(m['labels'][i],round(float(np.linalg.norm(disp[i])),2)) for i in big],flush=True)
