import sys; sys.path.insert(0,'qm'); from common import *; from xtbtools import *
at,meta=load('qm/WT_xtal_S.xyz'); L=meta['labels']; I=lambda l:L.index(l)
os.makedirs('qm/ssa_S',exist_ok=True)
# state A: thiolate + Glu306-COOH (proton moved from Cys340 SG to Glu306 OE2)
at=list(at); h=I('CYS340:SG-H'); oe=I('GLU306:OE2'); cd=I('GLU306:CD')
v=at[oe][1]-at[cd][1]; at[h]=('H',at[oe][1]+v/np.linalg.norm(v)*0.98); L[h]='GLU306:OE2-H'
meta['labels']=L; meta['state']='thiolate/GluH'
r0,e0=xtb(at,meta['charge'],meta['frozen'],'qm/ssa_S/RC_xtb'); save('qm/ssa_S/RC_xtb.xyz',r0,dict(meta,energy_xtb=e0))
sg,c4,h4,c4n,o3=I('CYS340:SG'),I('SSA:C4'),I('SSA:C4-H'),I('NAD:C4N'),I('SSA:O3')
print('RC: S-C %.2f H-C4N %.2f O3..N340H %.2f O3..ND2H %.2f'%(dist(r0,sg,c4),dist(r0,h4,c4n),dist(r0,o3,I('CYS340:N-H')),min(dist(r0,o3,i) for i,l in enumerate(L) if l=='ASN205:ND2-H')))
s1=scan(r0,meta['charge'],meta['frozen'],'qm/ssa_S/scan_SC',sg,c4,[3.0,2.8,2.6,2.4,2.3,2.2,2.1,2.0,1.95,1.9])
th,e1=xtb(s1[-1][2],meta['charge'],meta['frozen'],'qm/ssa_S/THA_xtb'); save('qm/ssa_S/THA_xtb.xyz',th,dict(meta,energy_xtb=e1))
print('THA free opt: S-C %.2f dE %.2f H-C4N %.2f'%(dist(th,sg,c4),(e1-e0)*627.5,dist(th,h4,c4n)))
d0=dist(th,h4,c4n); s2=scan(th,meta['charge'],meta['frozen'],'qm/ssa_S/scan_HT',h4,c4n,list(np.arange(round(d0,1),1.05,-0.15)))
te,e2=xtb(s2[-1][2],meta['charge'],meta['frozen'],'qm/ssa_S/ACYL_xtb'); save('qm/ssa_S/ACYL_xtb.xyz',te,dict(meta,energy_xtb=e2))
print('ACYL free opt: dE %.2f S-C %.2f C-H %.2f H-C4N %.2f'%((e2-e0)*627.5,dist(te,sg,c4),dist(te,h4,c4),dist(te,h4,c4n)))
import pickle; pickle.dump(dict(s1=s1,s2=s2,e0=e0),open('qm/ssa_S/xtb_scans.pkl','wb'))
