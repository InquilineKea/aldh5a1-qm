import time, pyscf
from pyscf import gto
from gpu4pyscf.dft import rks
mol=gto.M(atom='''C 0 0 0; O 1.21 0 0; H -0.55 0.94 0; C -0.75 -1.30 0; H -0.2 -2.2 0; H -1.4 -1.3 0.88; H -1.4 -1.3 -0.88; S 0.3 0.6 2.6; H 1.5 0.2 2.9; H -0.6 0.1 3.4''',basis='def2-svp',charge=0)
t=time.time(); mf=rks.RKS(mol,xc='wb97x-d3bj').density_fit(); e=mf.kernel(); g=mf.nuc_grad_method().kernel()
print('E',e,'gradmax',abs(g).max(),'t',round(time.time()-t,1))
