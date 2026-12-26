"""Microsolvated reference models (no protein frame): CH3S- + aldehyde + 1 H2O donating to the carbonyl O.
site '12' = attack at carbonyl C (thiohemiacetal), '14' = attack at C-beta (Michael)."""
import sys,json,numpy as np; sys.path.insert(0,'qm')
from rdkit import Chem; from rdkit.Chem import AllChem
from xtbtools import xtb
SUB={'SSAH':'O=CCCC(=O)O','ACR':'O=CC=C','CRO':'O=C/C=C/C','HEX':'O=C/C=C/CCC','HHE':'O=C/C=C/[C@@H](O)CC','HNE':'O=C/C=C/[C@@H](O)CCCCC'}
def build(name,site):
    mol=Chem.AddHs(Chem.MolFromSmiles(SUB[name])); AllChem.EmbedMolecule(mol,randomSeed=11); AllChem.MMFFOptimizeMolecule(mol)
    P=mol.GetConformer().GetPositions(); sy=[a.GetSymbol() for a in mol.GetAtoms()]
    o,c1,c2=mol.GetSubstructMatch(Chem.MolFromSmarts('O=[CH]C'))
    if site=='14': c3=mol.GetSubstructMatch(Chem.MolFromSmarts('O=[CH]C=C'))[3]; tgt,a,b=c3,c2,[x.GetIdx() for x in mol.GetAtomWithIdx(c3).GetNeighbors() if x.GetIdx()!=c2][0]
    else: tgt,a,b=c1,o,c2
    nrm=np.cross(P[a]-P[tgt],P[b]-P[tgt]); nrm/=np.linalg.norm(nrm)
    S=P[tgt]+2.9*nrm; C=S+1.82*(nrm*0.3+np.cross(nrm,P[a]-P[tgt])/np.linalg.norm(np.cross(nrm,P[a]-P[tgt]))*0.95)
    v=np.cross(nrm,[1,0,0]); v/=np.linalg.norm(v); w=np.cross(nrm,v)
    u=(C-S)/np.linalg.norm(C-S); e1=np.cross(u,nrm); e1/=np.linalg.norm(e1); e2=np.cross(u,e1)
    Hs=[C+1.09*(0.33*u+0.94*(np.cos(t)*e1+np.sin(t)*e2)) for t in (0,2.094,4.189)]
    d=P[o]-P[c1]; d/=np.linalg.norm(d); Ow=P[o]+2.8*(d*0.8-nrm*0.6)/np.linalg.norm(d*0.8-nrm*0.6); hv=(P[o]-Ow)/np.linalg.norm(P[o]-Ow)
    H1=Ow+0.97*hv; H2=Ow+0.97*(np.cross(hv,nrm)*0.95-hv*0.3)
    at=[(s,x) for s,x in zip(sy,P)]+[('S',S),('C',C)]+[('H',h) for h in Hs]+[('O',Ow),('H',H1),('H',H2)]
    n=len(sy); lab=[f'{name}:{s}{i}' for i,s in enumerate(sy)]+['MeS:S','MeS:C','MeS:H','MeS:H','MeS:H','WAT:O','WAT:H','WAT:H']
    q=-1+Chem.GetFormalCharge(mol)
    at,e=xtb(at,q,[],f'qm/small/{name}_{site}_pre',cons=[(n,tgt,2.9)],fc=1.0)
    meta=dict(charge=q,frozen=[],labels=lab,S=n,target=tgt,carbonylC=c1,carbonylO=o,site=site)
    with open(f'qm/small/{name}_{site}.xyz','w') as f:
        f.write(f'{len(at)}\n{name} {site}\n'); [f.write('%-2s %12.6f %12.6f %12.6f\n'%(s,*x)) for s,x in at]
    json.dump(meta,open(f'qm/small/{name}_{site}.json','w')); return n,tgt
if __name__=='__main__':
    for nm in SUB:
        for site in ('12','14'):
            if site=='14' and nm=='SSAH': continue
            print(nm,site,build(nm,site))
