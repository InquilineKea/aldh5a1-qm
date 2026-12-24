"""Single points on fixed geometries with several functionals/basis sets (C-PCM eps=4 unless --eps).
usage: run_sp.py OUT.json GEOM.xyz [GEOM.xyz ...] [--methods xc/basis,xc/basis,...] [--eps 4.0]
Appends to OUT.json: {geom: {method: energy_Eh}}; already-present entries are skipped (restartable)."""
import sys,argparse; sys.path.insert(0,'qm'); from common import *
ap=argparse.ArgumentParser(); ap.add_argument('out'); ap.add_argument('geoms',nargs='+')
ap.add_argument('--methods',default='b3lyp-d3bj/def2-svp,b3lyp-d3bj/def2-tzvp,b3lyp-d3bj/def2-tzvpd,pbe0-d3bj/def2-tzvp,wb97x-d3bj/def2-tzvp,m062x-d3zero/def2-tzvp')
ap.add_argument('--eps',type=float,default=4.0); a=ap.parse_args()
res=json.load(open(a.out)) if os.path.exists(a.out) else {}
for g in a.geoms:
    at,meta=load(g); r=res.setdefault(g,{})
    for m in a.methods.split(','):
        key=m+('' if a.eps==4.0 else f'/eps{a.eps:g}')
        if key in r: continue
        xc,bs=m.split('/'); t=time.time()
        try:
            mf=make_mf(at,meta['charge'],xc=xc,basis=bs,eps=a.eps,log=a.out+'.log',df=True); e=float(mf.kernel()); ok=bool(mf.converged)
        except Exception as ex: e=None; ok=False; print('FAILED',g,key,repr(ex)[:200],flush=True)
        r[key]=e if ok else None; json.dump(res,open(a.out,'w'),indent=1); print('SP',g,key,e,ok,round(time.time()-t),flush=True)
        try:
            import cupy; del mf; cupy.get_default_memory_pool().free_all_blocks()
        except Exception: pass
