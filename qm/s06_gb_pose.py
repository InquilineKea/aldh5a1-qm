"""General-base deacylation start: xTB stage3 of s05 (Ow-C 2.21, water still H-bonded to Glu306 OE2) as the start of a DFT relaxed scan of
Ow-C with the Ow...OE2 heavy-atom distance held (proton free to transfer). Starting guess only (modelled)."""
import sys; sys.path.insert(0,'qm'); from common import *
at0,meta=load('qm/hyd/dft/HRC.opt.xyz'); L=open('qm/hyd/ti_stage3.xtb/xtbopt.xyz').read().split('\n')
at=[(l.split()[0],np.array(l.split()[1:4],float)) for l in L[2:2+len(at0)]]
for i in meta['frozen']: assert np.linalg.norm(at[i][1]-at0[i][1])<1e-3,i
m=dict(meta); m['state']='general-base water attack start (Ow-C 2.21, Ow-OE2 2.49)'; m['source']='qm/hyd/ti_stage3.xtb'
for k in ('energy','converged','freqs_cm1','wall_s'): m.pop(k,None)
save('qm/hyd/GB_guess.xyz',at,m,'GB water attack guess')
