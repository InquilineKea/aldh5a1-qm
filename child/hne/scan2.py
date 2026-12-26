"""Restartable relaxed scan along one distance (same level/constraints as run_scan_ts.py, scan part only).
usage: scan2.py IN.xyz TAG i j v1,v2,... [--keep i j d]... [--maxsteps N]
Writes TAG.scanNN.opt.xyz/json; skips points already present. Prints the energy profile."""
import sys,argparse,os; sys.path.insert(0,'qm'); from common import *
ap=argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('tag'); ap.add_argument('i',type=int); ap.add_argument('j',type=int); ap.add_argument('vals')
ap.add_argument('--keep',nargs=3,action='append',default=[]); ap.add_argument('--maxsteps',type=int,default=40); ap.add_argument('--start',type=int,default=0)
a=ap.parse_args(); at,meta=load(a.inp); meta={k:v for k,v in meta.items() if k in('charge','frozen','labels','source','state')}
keep=[(int(i),int(j),float(d)) for i,j,d in a.keep]; e0=None
for k,v in enumerate(float(x) for x in a.vals.split(',')):
    k+=a.start; t=f'{a.tag}.scan{k:02d}'
    if os.path.exists(t+'.opt.xyz'): at,m=load(t+'.opt.xyz')
    else:
        at,m,mf=optimize(at,meta,t,sets=[(a.i,a.j,v)]+keep,maxsteps=a.maxsteps)
        m['scan']=[a.i,a.j,v]; save(t+'.opt.xyz',at,m,f"{t} d={v} E={m['energy']:.8f} conv={m['converged']}")
    e0=e0 if e0 is not None else m['energy']
    print('SCAN %s %.3f %.8f %7.2f conv=%s'%(a.tag,v,m['energy'],(m['energy']-e0)*627.509,m['converged']),flush=True)
