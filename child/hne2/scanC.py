"""scan driver: xtb pre-relax to target, then DFT constrained opt; sequential, one GPU job at a time.
usage: scanC.py IN.xyz TAG i j v1,v2,... [--maxsteps N]"""
import sys,argparse,os,subprocess; sys.path.insert(0,'qm'); from common import *
ap=argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('tag'); ap.add_argument('i',type=int); ap.add_argument('j',type=int); ap.add_argument('vals')
ap.add_argument('--maxsteps',type=int,default=10)
a=ap.parse_args(); at,meta=load(a.inp); meta={k:v for k,v in meta.items() if k in('charge','frozen','labels','source','state')}
e0=None; cur=a.inp
for k,v in enumerate(float(x) for x in a.vals.split(',')):
    t=f'{a.tag}.scan{k:02d}'
    if os.path.exists(t+'.opt.xyz'):
        at,m=load(t+'.opt.xyz')
    else:
        xo=t+'.xtbpre.xyz'
        subprocess.run(['env/bin/python','xtb_pre.py',cur,xo,str(a.i),str(a.j),str(v)],check=True)
        atx,_=load(xo); at,m,mf=optimize(atx,meta,t,sets=[(a.i,a.j,v)],maxsteps=a.maxsteps)
        m['scan']=[a.i,a.j,v]; save(t+'.opt.xyz',at,m,f"{t} d={v} E={m['energy']:.8f} conv={m['converged']}")
    cur=t+'.opt.xyz'
    e0=e0 if e0 is not None else m['energy']
    print('SCAN %s %.3f %.8f %7.2f conv=%s'%(a.tag,v,m['energy'],(m['energy']-e0)*627.509,m['converged']),flush=True)
