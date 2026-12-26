"""Carve the Cys340-X341-Cys342 loop from oxidised 2W8N (disulfide) and reduced 2W8O (dithiol) crystal structures.
Model: HC(=O)-Cys340-Gly341(Val side chain truncated to H)-Cys342-NH2 ; CA atoms + caps frozen at crystal positions. H added by PDBFixer."""
import io, json, numpy as np
from pdbfixer import PDBFixer
from openmm import app, unit
for code in ('2W8N','2W8O'):
    fx=PDBFixer(filename=f'structures/{code}.pdb'); fx.removeHeterogens(False); fx.findMissingResidues(); fx.missingResidues={}
    fx.findMissingAtoms(); fx.addMissingAtoms(); fx.addMissingHydrogens(7.0)
    X=np.array(fx.positions.value_in_unit(unit.angstrom)); top=fx.topology
    R={r.id:r for r in list(top.chains())[0].residues()}
    keep={'339':{'C','O'},'340':None,'341':{'N','H','CA','HA','C','O'},'342':None,'343':{'N','H'}}
    idx=[];lab=[]
    for rid,names in keep.items():
        for a in R[rid].atoms():
            if names is None or a.name in names: idx.append(a.index); lab.append(f'{R[rid].name}{rid}:{a.name}')
    ks=set(idx); nb={i:[] for i in idx}
    for b in top.bonds():
        for x,y in ((b[0],b[1]),(b[1],b[0])):
            if x.index in ks: nb[x.index].append(y)
    at=[];L=[];fz=[]
    for i,l in zip(idx,lab):
        a=[x for x in top.atoms() if x.index==i][0]; at.append((a.element.symbol,X[i])); L.append(l)
        if a.name=='CA': fz.append(len(at)-1)
        for j in nb[i]:
            if j.index not in ks and j.element.symbol!='H':
                v=X[j.index]-X[i]; v/=np.linalg.norm(v); at.append(('H',X[i]+v*(1.01 if a.element.symbol=='N' else 1.09))); L.append(l+'-cap'); fz.append(len(at)-1)
                if a.index not in [idx[k] for k in fz if k<len(idx)] and a.name in('C','N'): fz.append(len(at)-2)
    sg=[k for k,l in enumerate(L) if l.endswith(':SG')]; print(code,len(at),'atoms S-S %.2f'%np.linalg.norm(at[sg[0]][1]-at[sg[1]][1]),'HG present:',sum(l.endswith(':HG') for l in L))
    with open(f'qm/redox/loop_{code}.xyz','w') as f:
        f.write(f'{len(at)}\n{code} loop\n'); [f.write('%-2s %12.6f %12.6f %12.6f\n'%(s,*x)) for s,x in at]
    json.dump(dict(charge=0,frozen=sorted(set(fz)),labels=L,source=code),open(f'qm/redox/loop_{code}.json','w'))
