"""A coupled distance scan supplies guesses, never an assigned activation barrier.
Usage: python qm/run_relay_scan.py OPTIMIZED_REACTANT.xyz PREFIX
"""
import sys
from common import load, optimize, input_metadata, free_gpu
at,m=load(sys.argv[1]);tag=sys.argv[2]
if m.get('converged') is not True:
    raise SystemExit('Reactant optimization not converged; relay scan not started')
m=input_metadata(m)
moves=m['proton_relay']
import numpy as np
for v in moves:
    dh=np.linalg.norm(at[v['donor']][1]-at[v['h']][1])
    da=np.linalg.norm(at[v['donor']][1]-at[v['acceptor']][1])
    if abs(dh-v['reactant_bond'])>.3 or da>3.8:
        raise SystemExit(f'Relay not retained after free optimisation (D-H={dh:.2f}, D-A={da:.2f}); outputs preserved, scan not started')
# Fixed target distances at each point are removed during subsequent TS refinement.
for k,t in enumerate((0.,.2,.35,.5,.65,.8,1.)):
    constraints=[]
    for v in moves:
        d,h,a=v['donor'],v['h'],v['acceptor']
        constraints += [(d,h,(1-t)*v['reactant_bond']+t*1.85),
                        (a,h,(1-t)*1.85+t*v['product_bond'])]
    at,meta,mf=optimize(at,m,f'{tag}.scan{k:02d}',sets=constraints,maxsteps=60)
    print('RELAY',k,t,meta['energy'],meta['converged'],flush=True)
    del mf; free_gpu()
