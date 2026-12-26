import sys,time; sys.path.insert(0,'qm'); from common import *
at,meta=load(sys.argv[1]); mf=make_mf(at,meta['charge'],xc=sys.argv[2])
t=time.time(); e=mf.kernel(); t1=time.time()-t; g=mf.nuc_grad_method().kernel(); print(sys.argv[1:],mf.mol.nao,'E',e,'scf %.0fs grad %.0fs'%(t1,time.time()-t-t1),'gmax',abs(g).max())
