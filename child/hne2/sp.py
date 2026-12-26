"""usage: sp.py XYZorOPT TAG  full-grid single point energy"""
import sys; sys.path.insert(0,'qm'); from common import *
at,m=load(sys.argv[1])
mf=make_mf(at,m['charge'],log=sys.argv[2]+'.sp.log')
e=float(mf.kernel()); print('SP',sys.argv[1],'%.8f'%e,flush=True)
open(sys.argv[2]+'.sp.txt','w').write('%.8f\n'%e)
