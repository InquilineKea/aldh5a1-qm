"""Memory-limited single points; same Hamiltonian/grid as run_sp.py, unique logs per geometry.
GPU DF tensors are kept on host. Set QM_CPU=1 for CPU fallback. Does not overwrite failed originals.
"""
import argparse, json, os, time, traceback
from common import load, make_mf, free_gpu
from pyscf import lib
p=argparse.ArgumentParser(); p.add_argument('out'); p.add_argument('geoms',nargs='+'); a=p.parse_args()
lib.num_threads(4)
r=json.load(open(a.out)) if os.path.exists(a.out) else {}
for g in a.geoms:
    if r.get(g,{}).get('converged'): continue
    tag=a.out+'.'+os.path.basename(g); t=time.time()
    try:
        at,m=load(g); mf=make_mf(at,m['charge'],df=bool(int(os.environ.get('QM_DF','1'))),log=tag+'.log',verbose=4)
        mf.max_memory=12000
        if not os.environ.get('QM_CPU') and hasattr(mf,'with_df'): mf.with_df.use_gpu_memory=False
        energy=float(mf.kernel())
        r[g]=dict(energy=energy,converged=bool(mf.converged),method='b3lyp-d3bj/def2-svp',eps=4,wall_s=time.time()-t,backend='cpu' if os.environ.get('QM_CPU') else 'gpu-host-df')
    except Exception as e:
        traceback.print_exc(); r[g]=dict(energy=None,converged=False,error=repr(e),wall_s=time.time()-t)
    json.dump(r,open(a.out,'w'),indent=2); print(g,r[g],flush=True)
    try: del mf
    except NameError: pass
    free_gpu()
