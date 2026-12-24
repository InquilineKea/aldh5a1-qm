"""usage: sp2.py XYZ TAG XC BASIS  single point energy (full grid), in a fresh process"""
import sys; sys.path.insert(0,'qm'); from common import *
at,m=load(sys.argv[1])
mf=make_mf(at,m['charge'],xc=sys.argv[3],basis=sys.argv[4],log=sys.argv[2]+'.sp.log')
e=float(mf.kernel()); print('SP',sys.argv[1],sys.argv[3],sys.argv[4],'%.8f'%e,flush=True)
open(sys.argv[2]+'.sp.txt','w').write('%s %s %.8f\n'%(sys.argv[3],sys.argv[4],e))
