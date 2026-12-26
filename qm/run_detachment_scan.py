"""Local anchor-detachment scan, not a release PMF or enzyme off-rate."""
import sys
import numpy as np
from common import load,optimize,input_metadata,free_gpu
at,m=load(sys.argv[1]);tag=sys.argv[2]
if m.get('converged') is not True: raise SystemExit('Product-anchor optimisation did not converge')
for move in m.get('proton_relay',[]):
    ah=np.linalg.norm(at[move['acceptor']][1]-at[move['h']][1])
    if abs(ah-move['product_bond'])>.3:
        raise SystemExit('Proton-return state not retained; detachment scan not started')
coords=m['detachment_coordinates']; d0=[np.linalg.norm(at[i][1]-at[j][1]) for i,j in coords]
m=input_metadata(m)
for k,delta in enumerate((0.,.5,1.,1.5,2.,3.)):
    sets=[(i,j,float(d+delta)) for (i,j),d in zip(coords,d0)]
    at,meta,mf=optimize(at,m,f'{tag}.scan{k:02d}',sets=sets,maxsteps=60)
    print('LOCAL_DETACHMENT',delta,meta['energy'],meta['converged'],flush=True)
    del mf;free_gpu()
