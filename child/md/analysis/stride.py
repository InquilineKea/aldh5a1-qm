"""Stride the 10-ps solute trajectories to 100 ps/frame (frames 9,19,... = 0.1,0.2,... ns of production), re-imaged so the
complex is whole.  usage: stride.py VARIANT SEED -> traj/VARIANT_sSEED_100ps.dcd (+ traj/VARIANT_solute.pdb)"""
import sys, os, shutil, numpy as np, mdtraj as md
var,seed=sys.argv[1],sys.argv[2]; d=f'md/{var}'; os.makedirs('traj',exist_ok=True)
t=md.load(f'{d}/prod_s{seed}.dcd',top=f'{d}/solute.pdb')[9::10]; top=t.topology; ch=list(top.chains); L=t.unitcell_lengths; xyz=t.xyz.copy()
ai=lambda *cs:[a.index for c in cs for a in ch[c].atoms]
def re(atoms,anchor): xyz[:,atoms]-=(np.round((xyz[:,atoms].mean(1)-anchor)/L)*L)[:,None,:]
re(ai(1),xyz[:,ai(0)].mean(1))
for c,l in ((0,(2,3)),(0,(6,7)),(1,(4,5)),(1,(8,9))): re(ai(*l),xyz[:,top.select(f'chainid {c} and resSeq 340 and name SG')[0]])
t.xyz=xyz; t.save_dcd(f'traj/{var}_s{seed}_100ps.dcd'); shutil.copy(f'{d}/solute.pdb',f'traj/{var}_solute.pdb'); print(var,seed,t.n_frames)
