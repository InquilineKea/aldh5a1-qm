"""Deacylation model C = model B with Glu306 extended by CB (crystal-frame position from the medium cluster); CB and its cap frozen, CG released,
so the general base can swing about chi2/chi3. Starting guess only (modelled)."""
import sys; sys.path.insert(0,'qm'); from common import *
b,mb=load('qm/hyd/dft/B.RC.opt.xyz'); L=list(mb['labels']); a,m=load('qm/region/aHT.fwd_M.xyz'); LM=m['labels']
cg=L.index('GLU306:CG'); cap=L.index('GLU306:CG-cap'); assert np.linalg.norm(b[cg][1]-a[LM.index('GLU306:CG')][1])<1e-3
iCB=LM.index('GLU306:CB'); b=list(b); b[cap]=('C',a[iCB][1].copy()); L[cap]='GLU306:CB'
cb=a[iCB][1]; u=b[cg][1]-cb; u/=np.linalg.norm(u)   # rebuild CB hydrogens/cap tetrahedrally about CB (staggered w.r.t. current CG substituents not enforced; relaxed by DFT)
capv=a[LM.index('GLU306:CB-cap')][1]-cb; capv/=np.linalg.norm(capv); n=np.cross(u,capv); n/=np.linalg.norm(n); bis=-(u+capv); bis/=np.linalg.norm(bis)
for s,l,x in (('H','GLU306:CB-H',cb+1.09*(0.58*bis+0.815*n)),('H','GLU306:CB-H',cb+1.09*(0.58*bis-0.815*n)),('H','GLU306:CB-cap',cb+1.09*capv)): b.append((s,x)); L.append(l)
fz=[i for i in mb['frozen'] if i!=cg]; assert cap in fz; fz.append(len(b)-1)
mm={'labels':L,'frozen':fz,'charge':mb['charge'],'state':'deacylation model C: thioester, Glu306(-) with CB, water, no nicotinamide','source':'qm/hyd/dft/B.RC.opt.xyz + GLU306:CB from qm/region/aHT.fwd_M.xyz'}
save('qm/hyd/C_guess.xyz',b,mm,'deacylation C guess'); print(len(b),[L[i] for i in fz])
