"""Deacylation tetrahedral-intermediate (TI) guess, built inward: from the non-covalent deacylation complex HRC (water H-bonded to Glu306(-)),
staged GFN2-xTB restraints bring Ow->thioester C (1.55 A) while the water proton is passed to Glu306 OE2 (1.05 A). Starting guess only (modelled)."""
import sys; sys.path.insert(0,'qm'); from common import *; from xtbtools import *
at,meta=load('qm/hyd/dft/HRC.opt.xyz'); L=meta['labels']; I=L.index; fz=meta['frozen']
ow,c4,oe2,sg,o3=I('WAT:O'),I('SSA:C4'),I('GLU306:OE2'),I('CYS340:SG'),I('SSA:O3')
hw=min((I('WAT:H1'),I('WAT:H2')),key=lambda h: dist(at,h,oe2))
def rep(t,a): print(t,'Ow-C %.2f Hw-OE2 %.2f Hw-Ow %.2f Ow-OE2 %.2f S-C %.2f C-O %.2f'%(dist(a,ow,c4),dist(a,hw,oe2),dist(a,hw,ow),dist(a,ow,oe2),dist(a,sg,c4),dist(a,c4,o3)),flush=True)
rep('start',at)
for k,(oc,ho) in enumerate([(3.6,1.7),(3.0,1.7),(2.6,1.6),(2.2,1.45),(1.9,1.25),(1.7,1.1),(1.55,1.03)]):
    at,e=xtb(at,meta['charge'],fz,f'qm/hyd/ti_stage{k}',cons=[(ow,c4,oc),(hw,oe2,ho)],fc=1.0,nproc=4); rep('stage%d E %.6f'%(k,e),at)
m=dict(meta); m['state']='tetrahedral intermediate guess: C4(OH)(O-)(S-Cys340), Glu306-OE2-H'; m['source']='qm/hyd/dft/HRC.opt.xyz + staged xTB restraints'
for k in ('energy','converged','freqs_cm1','wall_s'): m.pop(k,None)
save('qm/hyd/TI_guess.xyz',at,m,'deacylation TI guess'); print('idx ow hw c4 oe2',ow,hw,c4,oe2)
