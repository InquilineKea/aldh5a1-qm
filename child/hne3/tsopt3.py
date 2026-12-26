"""TS opt from scan06 WITHOUT initial Hessian file (pyscf geometric 'file:' path recomputes Hessian internally and crashes); then +/- relaxations using the scan06 guess-Hessian imaginary mode if TS converges."""
import sys,os; sys.path.insert(0,'qm'); from common import *
tag='run3/TS14'
at,meta=load('run3/HSCAN.scan06.opt.xyz'); meta={k:v for k,v in meta.items() if k in('charge','frozen','labels','source','state')}
at2,m,mf=optimize(at,meta,tag+'.TSx',ts=True,maxsteps=50)
print('TSOPT E %.8f conv %s'%(m['energy'],m['converged']),flush=True)
