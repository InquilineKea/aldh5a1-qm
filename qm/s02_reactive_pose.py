"""Build a hydride-transfer-competent ('reactive') SSA pose in the small cluster: aldehyde H toward NAD C4N, carbonyl O toward Asn205 ND2/Cys340 NH.
GFN2-xTB staged restraints starting from the DFT reactant complex; output is only a STARTING GUESS for DFT (modelled pose, not experimental)."""
import sys; sys.path.insert(0,'qm'); from common import *; from xtbtools import *
at,meta=load('qm/ssa_S/dft/RC.opt.xyz'); L=meta['labels']; I=L.index
sg,c4,h4,c4n,o3,nd2,hn=I('CYS340:SG'),I('SSA:C4'),I('SSA:C4-H'),I('NAD:C4N'),I('SSA:O3'),I('ASN205:ND2'),I('CYS340:N-H')
q,fz=meta['charge'],meta['frozen']
def rep(tag,a): print(tag,'S-C %.2f H-C4N %.2f C-C4N %.2f O-ND2 %.2f O-HN340 %.2f S-C4N %.2f'%(dist(a,sg,c4),dist(a,h4,c4n),dist(a,c4,c4n),dist(a,o3,nd2),dist(a,o3,hn),dist(a,sg,c4n)),flush=True)
rep('start',at)
stages=[(3.4,4.2,5.5),(3.3,3.6,4.6),(3.2,3.1,3.8),(3.2,2.7,3.2),(3.0,2.6,3.0),(2.6,2.6,3.0),(2.3,2.6,3.0),(2.1,2.6,2.95),(1.95,2.6,2.9)]
for k,(sc,hc,on) in enumerate(stages):
    at,e=xtb(at,q,fz,f'qm/ssa_R/stage{k}',cons=[(sg,c4,sc),(h4,c4n,hc),(o3,nd2,on),(sg,c4n,3.7)],fc=1.0,nproc=2); rep('stage%d E %.6f'%(k,e),at)
m=dict(meta); [m.pop(x,None) for x in('energy','converged','wall_s','freqs_cm1','imag_mode','zpe','gcorr_vib','n_imag','lowest','freq_wall_s')]
m['pose']='reactive (modelled; xTB staged restraints from ssa_S RC)'; save('qm/ssa_R/THA_guess.xyz',at,m,'reactive-pose thiohemiacetal guess')
