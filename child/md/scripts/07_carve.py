"""Carve QM cluster from a full-atom frame. usage: 07_carve.py FRAME.pdb MODEL OUT.xyz
MODEL in S (small), M (medium), L (large). Writes xyz + .json (frozen atom indices, labels, charge for the
default protonation state: Cys340 thiol, Glu306 carboxylate, NAD+ fragment, SSA carboxylate)."""
import sys, json, numpy as np
from openmm import app, unit
frame,model,out=sys.argv[1:4]
p=app.PDBFile(frame); X=np.array(p.positions.value_in_unit(unit.angstrom)); top=p.topology
chains=list(top.chains()); A=chains[0]
ra={r.id:r for r in A.residues()}
nb={a.index:[] for a in top.atoms()}
for b in top.bonds(): nb[b[0].index].append(b[1]); nb[b[1].index].append(b[0])
SC=lambda *n: set(n)
spec={  # residue -> heavy atoms kept (cuts are capped with H; the kept atom at the cut is frozen)
 'S':{'339':SC('C','O'),'340':SC('N','CA','CB','SG'),'306':SC('CG','CD','OE1','OE2'),'205':SC('CB','CG','OD1','ND2')},
 'M':{'339':SC('C','O'),'340':SC('N','CA','C','O','CB','SG'),'341':SC('N'),'306':SC('CB','CG','CD','OE1','OE2'),
      '205':SC('CB','CG','OD1','ND2'),'213':SC('CD','NE','CZ','NH1','NH2'),'334':SC('CD','NE','CZ','NH1','NH2'),
      '498':SC('CB','OG'),'342':SC('CB','SG')},
}
spec['L']=dict(spec['M']); spec['L'].update({'214':SC('CD','CE','NZ'),'515':SC('CG','CD','OE1','OE2'),'283':SC('CB','OG1','CG2'),
      '210':SC('CG','SD','CE'),'307':SC('N','CA','C','O'),'306':SC('N','CA','C','O','CB','CG','CD','OE1','OE2'),'308':SC('N','CA'),'305':SC('C','O'),
      '466':SC('CB','CG','CD1','CD2'),'203':SC('CB','CG','CD')})
keep=[];label={}
for rid,names in spec[model].items():
    for a in ra[rid].atoms():
        if a.name in names: keep.append(a.index); label[a.index]=f'{ra[rid].name}{rid}:{a.name}'
# ligands: PDB reader splits heavy atoms / H into separate residues; use order
lig=[r for r in top.residues() if r.name in('NAD','SSA')]
nadh=[a.index for a in lig[0].atoms()]; ssah=[a.index for a in [r for r in lig if r.name=='SSA'][0].atoms()]
NADN="PA O1A O2A O5B C5B C4B O4B C3B O3B C2B O2B C1B N9A C8A N7A C5A C6A N6A N1A C2A N3A C4A O3 PN O1N O2N O5D C5D C4D O4D C3D O3D C2D O2D C1D N1N C2N C3N C7N O7N N7N C4N C5N C6N".split()
nadi=dict(zip(NADN,nadh)); ssai=dict(zip("C1 O1 O2 C2 C3 C4 O3".split(),ssah))
nk={'S':"C1D N1N C2N C3N C7N O7N N7N C4N C5N C6N", 'M':"C4D O4D C3D O3D C2D O2D C1D N1N C2N C3N C7N O7N N7N C4N C5N C6N"}; nk['L']=nk['M']
ligheavy={}
for n in nk[model].split(): ligheavy[nadi[n]]='NAD:'+n
for n,i in ssai.items(): ligheavy[i]='SSA:'+n
allH=[a.index for a in top.atoms() if a.element.symbol=='H' and a.residue.name in('NAD','SSA')]
lignb={i:[] for i in list(nadi.values())+list(ssai.values())}
for h in allH:
    d=np.linalg.norm(X[list(lignb)]-X[h],axis=1); j=list(lignb)[int(d.argmin())]
    if d.min()<1.3: lignb[j].append(h)
# heavy-heavy ligand bonds by distance
lh=list(lignb); ligbond={i:[j for j in lh if j!=i and np.linalg.norm(X[i]-X[j])<1.95] for i in lh}
atoms=[];frozen=[]
def add(sym,xyz,lab,fr=False):
    atoms.append((sym,xyz,lab)); 
    if fr: frozen.append(len(atoms)-1)
def cap(i,j):  # H on i replacing j
    v=X[j]-X[i]; v/=np.linalg.norm(v); return X[i]+v*(1.01 if top_sym[i]=='N' else 1.09)
top_sym={a.index:a.element.symbol for a in top.atoms()}; name={a.index:a for a in top.atoms()}
ks=set(keep)
for i in keep:
    cuts=[j for j in nb[i] if j.element.symbol!='H' and j.index not in ks]
    add(top_sym[i],X[i],label[i],fr=bool(cuts))
    for h in nb[i]:
        if h.element.symbol=='H': add('H',X[h.index],label[i]+'-H')
    for j in cuts: add('H',cap(i,j.index),label[i]+'-cap',fr=True)
for i,lab in ligheavy.items():
    cuts=[j for j in ligbond[i] if j not in ligheavy]
    add(top_sym[i],X[i],lab,fr=(bool(cuts) and lab.startswith('NAD')) or (model=='S' and lab=='SSA:C1'))
    for h in lignb[i]: add('H',X[h],lab+'-H')
    for j in cuts: add('H',cap(i,j),lab+'-cap',fr=True)
# waters: O within 3.5 A of Glu306 carboxylate O, Cys340 SG, SSA aldehyde C/O (S: none)
if model!='S':
    probes=[X[i] for i in keep if label[i].split(':')[1] in('OE1','OE2','SG') and label[i][:6] in('GLU306','CYS340')]+[X[ssai['C4']],X[ssai['O3']],X[ssai['O1']],X[ssai['O2']]]
    for r in top.residues():
        if r.name=='HOH':
            o=[a for a in r.atoms() if a.element.symbol=='O'][0]
            if min(np.linalg.norm(X[o.index]-q) for q in probes)<3.4:
                for a in r.atoms(): add(a.element.symbol,X[a.index],f'HOH{r.id}:{a.name}')
q={'S':0+(-1)+0+1-1,'M':0-1+0+1+1+0+0+1-1,'L':0-1+0+1+1+0+0+1-1+1-1}[model]
with open(out,'w') as f:
    f.write(f'{len(atoms)}\n{model} cluster from {frame}; charge {q}\n')
    for s,x,l in atoms: f.write('%-2s %12.6f %12.6f %12.6f\n'%(s,*x))
json.dump({'charge':q,'frozen':frozen,'labels':[a[2] for a in atoms],'source':frame},open(out.replace('.xyz','.json'),'w'),indent=0)
print(model,len(atoms),'atoms; charge',q,'; frozen',len(frozen),'; waters',sum(l.endswith(':O') and l.startswith('HOH') for _,_,l in atoms))
