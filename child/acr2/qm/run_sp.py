"""Single points (C-PCM eps=4, same as geometries) on optimised structures with several functionals/def2-TZVP.
Results appended to FILE.sp.json next to each structure (resumable). usage: run_sp.py [--xc a,b,c] [--basis B] F1.opt.xyz F2.opt.xyz ..."""
import sys,argparse,time; sys.path.insert(0,'qm'); from common import *
ap=argparse.ArgumentParser(); ap.add_argument('files',nargs='+'); ap.add_argument('--xc',default='wb97x-d3bj,m062x,pbe0-d3bj'); ap.add_argument('--basis',default='def2-tzvp')
a=ap.parse_args()
for fn in a.files:
    at,meta=load(fn); out=fn.replace('.xyz','.sp.json')
    res=json.load(open(out)) if os.path.exists(out) else {}
    for xc in a.xc.split(','):
        key=f'{xc}/{a.basis}'
        if key in res: continue
        t=time.time(); mf=make_mf(at,meta['charge'],xc,a.basis,log=fn.replace('.xyz',f'.sp_{xc}.log')); e=float(mf.kernel())
        res[key]=dict(energy=e,converged=bool(mf.converged),wall_s=round(time.time()-t)); json.dump(res,open(out,'w'),indent=1)
        print('SP',fn,key,'%.8f'%e,'conv',mf.converged,'%ds'%(time.time()-t),flush=True)
