"""usage: run_freq.py TAG   (reads TAG.opt.xyz/json; fresh-process partial-Hessian frequencies; writes TAG.hessian.npy and updates TAG.opt.json)"""
import sys,os
if os.environ.get('QM_UM'):
    import cupy; cupy.cuda.set_allocator(cupy.cuda.MemoryPool(cupy.cuda.malloc_managed).malloc)
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from common import *
DF=None if len(sys.argv)<3 else bool(int(sys.argv[2]))
tag=sys.argv[1]; at,meta=load(tag+'.opt.xyz'); t=time.time()
mf=make_mf(at,meta['charge'],xc=meta.get('xc','b3lyp-d3bj'),basis=meta.get('basis','def2-svp'),eps=meta.get('eps',4.0),log=tag+".freq.log",df=DF); e=mf.kernel()
if not mf.converged: raise RuntimeError('Frequency SCF did not converge')
try:
    import cupy; cupy.get_default_memory_pool().free_all_blocks()
except ImportError: pass
fr,H,info,mode,act=partial_hessian_freqs(mf,meta['frozen'],raw=tag+'.hessian_raw.npy'); np.save(tag+'.hessian.npy',H)
meta['freq_scf_converged']=True; meta['freq_scf_energy']=float(e); meta.update(info); meta['freqs_cm1']=[float(x) for x in fr]; meta['energy']=float(e); meta['imag_mode']=mode.tolist(); meta['freq_wall_s']=round(time.time()-t)
save(tag+'.opt.xyz',at,meta,f"{tag} E={e:.8f} nimag={info['n_imag']} lowest={info['lowest'][:2]}")
print(tag,'E',e,'freq lowest',info['lowest'],'nimag',info['n_imag'],'ZPE',info['zpe'],'Gcorr',info['gcorr_vib'],'t',meta['freq_wall_s'],flush=True)
