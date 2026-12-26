"""Deacylation model B: thioester acyl-enzyme with the reduced nicotinamide REMOVED (models the cofactor having left/retracted from the
hydride-transfer position, as required for deacylation in ALDH structures of other family members; modelled assumption, not an ALDH5A1 observation).
Water placed on the vacated face, staged GFN2-xTB restraints toward Glu306 OE2 and the thioester C while the carbonyl O stays in the oxyanion hole."""
import sys; sys.path.insert(0,'qm'); from common import *; from xtbtools import *
at0,meta=load('qm/hyd/dft/HRC.opt.xyz'); L0=meta['labels']
# hydride now on NAD C4N is still labelled SSA:C4-H -> drop it with the NAD fragment; drop old water
c4n=L0.index('NAD:C4N'); hyd=[i for i,l in enumerate(L0) if l=='SSA:C4-H' and dist(at0,i,c4n)<1.3]
drop=set(i for i,l in enumerate(L0) if l.startswith('NAD:') or l.startswith('WAT:'))|set(hyd)
keep=[i for i in range(len(at0)) if i not in drop]; at=[at0[i] for i in keep]; L=[L0[i] for i in keep]; fz=[keep.index(i) for i in meta['frozen'] if i in keep]
I=L.index; c4,oe2,o3,sg=I('SSA:C4'),I('GLU306:OE2'),I('SSA:O3'),I('CYS340:SG'); hn=[i for i,l in enumerate(L) if l=='CYS340:N-H'][0]
p=at0[c4n][1]; at+= [('O',p.copy()),('H',p+np.array([0.6,0.75,0])),('H',p+np.array([0.6,-0.75,0]))]; L+=['WAT:O','WAT:H1','WAT:H2']; ow=len(at)-3
print('natoms',len(at),'dropped',len(drop),'frozen',len(fz),'charge',meta['charge'])
def rep(t,a): 
    hw=min((ow+1,ow+2),key=lambda h: dist(a,h,oe2))
    print(t,'Ow-C %.2f Ow-OE2 %.2f Hw-OE2 %.2f S-C %.2f C-O %.2f O3-HN %.2f'%(dist(a,ow,c4),dist(a,ow,oe2),dist(a,hw,oe2),dist(a,sg,c4),dist(a,c4,o3),dist(a,o3,hn)),flush=True)
rep('start',at)
for k,(oc,oo) in enumerate([(3.4,3.6),(3.2,3.1),(3.0,2.8),(2.8,2.7)]):
    at,e=xtb(at,meta['charge'],fz,f'qm/hyd/b_stage{k}',cons=[(ow,c4,oc),(ow,oe2,oo),(o3,hn,1.9)],fc=1.0,nproc=4); rep('stage%d E %.6f'%(k,e),at)
m={'labels':L,'frozen':fz,'charge':meta['charge'],'state':'deacylation model B: thioester, Glu306(-), water, no nicotinamide','source':'qm/hyd/dft/HRC.opt.xyz minus NADH fragment + staged xTB'}
save('qm/hyd/B_guess.xyz',at,m,'deacylation B guess'); print('idx ow c4 oe2 o3 hn',ow,c4,oe2,o3,hn)
