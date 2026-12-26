"""Phase-3 free or restrained optimization with tighter minimum criteria; preserves earlier source scripts.
Run from bundle root: run_min.py input.xyz tag [--maxsteps N] [--set i j d].
"""
import sys,argparse,time
sys.path.insert(0,'qm')
from common import *
from pyscf.geomopt import geometric_solver
ap=argparse.ArgumentParser();ap.add_argument('inp');ap.add_argument('tag');ap.add_argument('--maxsteps',type=int,default=100);ap.add_argument('--set',nargs=3,action='append',default=[]);a=ap.parse_args()
at,m=load(a.inp)
for k in ('freqs_cm1','lowest','lowest_mode','imag_mode','zpe','gcorr_vib','n_imag','hessian_method','freq_scf_energy','converged','ts_optimizer','ts_final_gmax','ts_final_grms','ts_steps'):m.pop(k,None)
at=resume_geometry(at,a.tag);sets=[(int(i),int(j),float(r)) for i,j,r in a.set]
write_constraints(a.tag+'.constraints.txt',m['frozen'],sets)
p=dict(constraints=a.tag+'.constraints.txt',prefix=a.tag,convergence_set='GAU',convergence_energy=1e-6,convergence_drms=0.003,convergence_dmax=0.006,enforce=0.1 if sets else 0.)
t=time.time();mf=make_mf(at,m['charge'],log=a.tag+'.pyscf.log');conv,mol=geometric_solver.kernel(mf,maxsteps=a.maxsteps,**p)
at=[(mol.atom_symbol(i),mol.atom_coords(unit='Ang')[i]) for i in range(mol.natm)]
mf=make_mf(at,m['charge'],log=a.tag+'.final.log');energy=float(mf.kernel())
m.update(energy=energy,converged=bool(conv),scf_converged=bool(mf.converged),wall_s=time.time()-t,xc='b3lyp-d3bj',basis='def2-svp',eps=4.0,optimization_settings=p)
save(a.tag+'.opt.xyz',at,m,f'{a.tag} E={energy:.10f} conv={conv}')
print('OPT',a.tag,energy,'conv',conv,'seconds',time.time()-t,flush=True)
