"""Deacylation model: thioester + NADH product (aHT.fwd) with Glu306 deprotonated (general base; its proton assumed lost to solvent, charge -2)
and ONE modelled water placed between Glu306 OE2 and the thioester carbon. GFN2-xTB staged restraints -> starting guess only (modelled, not experimental)."""
import sys; sys.path.insert(0,'qm'); from common import *; from xtbtools import *
at,meta=load('qm/ssa_R/dft/aHT.fwd.opt.xyz'); L=list(meta['labels'])
h=L.index('GLU306:OE2-H'); at=[a for i,a in enumerate(at) if i!=h]; L.pop(h); fz=[i-(i>h) for i in meta['frozen']]
I=L.index; c4,oe2,oe1,sg,o3=I('SSA:C4'),I('GLU306:OE2'),I('GLU306:OE1'),I('CYS340:SG'),I('SSA:O3')
X=lambda i: at[i][1]
u=(X(oe2)-X(c4)); u/=np.linalg.norm(u); o=X(c4)+2.9*u
h1=o+0.97*u; v=np.cross(u,X(o3)-X(c4)); v/=np.linalg.norm(v); h2=o+0.97*(-0.25*u+0.97*v)
at+= [('O',o),('H',h1),('H',h2)]; L+=['WAT:O','WAT:H1','WAT:H2']; ow,hw=len(at)-3,len(at)-2
m=dict(charge=-2,frozen=fz,labels=L,source='qm/ssa_R/dft/aHT.fwd.opt.xyz minus GLU306:OE2-H plus one modelled water',state='thioester/NADH/Glu306(-)/H2O',pose=meta.get('pose'),variant=meta.get('variant'))
def rep(t,a): print(t,'Ow-C %.2f Hw-OE2 %.2f Ow-OE2 %.2f S-C %.2f C-O %.2f'%(dist(a,ow,c4),dist(a,hw,oe2),dist(a,ow,oe2),dist(a,sg,c4),dist(a,c4,o3)),flush=True)
rep('start',at)
for k,(oc,ho) in enumerate([(3.2,2.2),(3.0,1.9),(2.8,1.75)]):
    at,e=xtb(at,-2,fz,f'qm/hyd/stage{k}',cons=[(ow,c4,oc),(hw,oe2,ho)],fc=0.5,nproc=4); rep('stage%d E %.6f'%(k,e),at)
save('qm/hyd/HRC_guess.xyz',at,m,'deacylation reactant guess'); print('idx ow hw c4 oe2 sg',ow,hw,c4,oe2,sg)
