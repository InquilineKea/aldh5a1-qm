import sys,time; sys.path.insert(0,'qm'); from common import *
at,meta=load(sys.argv[1])
for grid,tol in (((75,302),1e-8),):
    mf=make_mf(at,meta['charge'],verbose=4,log=f'run/prof_{grid[0]}.log'); mf.grids.atom_grid=grid; mf.conv_tol=tol
    t=time.time(); e=mf.kernel(); t1=time.time()-t; g=mf.nuc_grad_method().kernel(); t2=time.time()-t-t1
    print(grid,tol,'E',e,'scf %.0fs grad %.0fs'%(t1,t2),'cycles',mf.cycles if hasattr(mf,'cycles') else '?',flush=True)
    if grid[0]==75: g0=g
    else: print('max grad diff',abs(g-g0).max())
