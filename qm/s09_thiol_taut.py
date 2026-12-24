"""Protonation tautomer of the SSA reactant complex: Cys340-SH / Glu306(-) built from the thiolate/Glu306-H complex aRC by moving the
Glu306 OE2 proton onto SG (1.34 A, pointing at OE2). Thermodynamic comparison only; no proton-transfer path (no bridging water in the small cluster)."""
import sys; sys.path.insert(0,'qm'); from common import *; from xtbtools import *
at,meta=load('qm/ssa_R/dft/aRC.opt.xyz'); L=meta['labels']; I=L.index
h,sg,oe2=I('GLU306:OE2-H'),I('CYS340:SG'),I('GLU306:OE2')
print('SG-OE2 %.2f SG-H %.2f'%(dist(at,sg,oe2),dist(at,sg,h)))
v=at[oe2][1]-at[sg][1]; v/=np.linalg.norm(v); at[h]=(at[h][0],at[sg][1]+1.34*v)
m=dict(meta); m['state']='thiol/Glu(-)'; m['labels']=list(L); m['labels'][h]='CYS340:SG-H'; m['source']='qm/ssa_R/dft/aRC.opt.xyz, proton moved OE2->SG'
for k in ('energy','converged','freqs_cm1','wall_s'): m.pop(k,None)
save('qm/ssa_R/aRC_SH.xyz',at,m,'SSA reactant complex, Cys340 thiol / Glu306 carboxylate')
