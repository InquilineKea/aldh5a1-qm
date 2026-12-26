"""Replace SSA in a carved cluster by another aldehyde, superposing O=C-C(alpha) on SSA O3=C4-C3 and choosing the
RDKit conformer with the fewest steric clashes against the full protein+NAD (restrained-minimised 2W8Q-based model).
This is pose construction for a QM starting point, NOT evidence of binding or turnover.
usage: 08_place_enal.py CLUSTER.xyz NAME SMILES OUT.xyz"""
import sys, json, numpy as np
from rdkit import Chem; from rdkit.Chem import AllChem
from openmm import app, unit
cl,name,smi,out=sys.argv[1:5]
L=open(cl).read().split('\n'); n=int(L[0]); at=[(l.split()[0],np.array(l.split()[1:4],float)) for l in L[2:2+n]]; meta=json.load(open(cl.replace('.xyz','.json')))
lab=meta['labels']; ref=np.array([at[lab.index(x)][1] for x in('SSA:O3','SSA:C4','SSA:C3')])
p=app.PDBFile('md/WT/min.pdb'); X=np.array(p.positions.value_in_unit(unit.angstrom))
env=np.array([X[a.index] for a in p.topology.atoms() if a.element.symbol!='H' and a.residue.name not in('HOH','NA','CL','SSA') and not (a.residue.id=='340' and a.name=='SG' and a.residue.chain.index==0)])
env=env[np.linalg.norm(env-ref[1],axis=1)<20]
mol=Chem.AddHs(Chem.MolFromSmiles(smi)); cids=AllChem.EmbedMultipleConfs(mol,400,randomSeed=7); AllChem.MMFFOptimizeMoleculeConfs(mol)
patt=mol.GetSubstructMatch(Chem.MolFromSmarts('O=[CH]C')); heavy=[a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()>1]
best=None
for c in cids:
    P=mol.GetConformer(c).GetPositions(); A=P[list(patt)]
    ca,cb=A.mean(0),ref.mean(0); U,S,Vt=np.linalg.svd((A-ca).T@(ref-cb)); d=np.sign(np.linalg.det(U@Vt)); R=U@np.diag([1,1,d])@Vt
    Q=(P-ca)@R+cb; dm=np.linalg.norm(Q[heavy][:,None]-env[None],axis=2); score=(np.clip(3.3-dm,0,None)**2).sum()
    if best is None or score<best[0]: best=(score,Q,dm.min(),int((dm<3.0).sum()))
print(name,'best clash score %.2f min heavy-atom distance %.2f, contacts<3.0A: %d'%(best[0],best[2],best[3]))
keep=[i for i,l in enumerate(lab) if not l.startswith('SSA')]; old2new={o:k for k,o in enumerate(keep)}
at2=[at[i] for i in keep]; lab2=[lab[i] for i in keep]; fz=[old2new[i] for i in meta['frozen'] if i in old2new]
cnt={}; names={}
order=[]  # name atoms along the chain from aldehyde: O1,C1,C2,...
for a in mol.GetAtoms():
    if a.GetAtomicNum()>1:
        s=a.GetSymbol(); 
        if a.GetIdx()==patt[0]: names[a.GetIdx()]='O1'
for k,ci in enumerate([a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol()=='C']): names[ci]=f'C{k+1}'
for a in mol.GetAtoms():
    if a.GetSymbol()=='O' and a.GetIdx() not in names: names[a.GetIdx()]='O'+names[[x.GetIdx() for x in a.GetNeighbors() if x.GetSymbol()=='C'][0]][1:]
for a in mol.GetAtoms():
    if a.GetAtomicNum()==1: names[a.GetIdx()]=names[a.GetNeighbors()[0].GetIdx()]+'-H'
for a in mol.GetAtoms(): at2.append((a.GetSymbol(),best[1][a.GetIdx()])); lab2.append(f'{name}:{names[a.GetIdx()]}')
nC=sum(a.GetSymbol()=='C' for a in mol.GetAtoms())
if nC>=6: fz.append(lab2.index(f'{name}:C{nC}'))   # anchor terminal carbon of long tails
q=meta['charge']+1+Chem.GetFormalCharge(mol)
m=dict(charge=q,frozen=fz,labels=lab2,source=meta['source'],pose=dict(clash_score=float(best[0]),min_dist=float(best[2])))
with open(out,'w') as f:
    f.write(f'{len(at2)}\n{name} in cluster; charge {q}\n'); [f.write('%-2s %12.6f %12.6f %12.6f\n'%(s,*x)) for s,x in at2]
json.dump(m,open(out.replace('.xyz','.json'),'w'),indent=0); print(len(at2),'atoms charge',q)
