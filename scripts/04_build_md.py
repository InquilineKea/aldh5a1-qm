"""Build holo human ALDH5A1 dimer (2W8Q frame; chain A + BIOMT op 2 partner) with
Cys340 restored from reduced WT 2W8O, NAD+ transplanted from ALDH2 1O04 (MODELLED),
SSA from 2W8Q (experimental pose in C340A). Variants: WT, H180Y, P182L.
usage: 04_build_md.py VARIANT   -> md/VARIANT/{system.xml,min.pdb,topology.pdb}"""
import sys, os, numpy as np, io
from Bio.PDB import PDBParser, Superimposer
from rdkit import Chem
from rdkit.Chem import AllChem
from pdbfixer import PDBFixer
from openmm import app, unit, XmlSerializer, CustomExternalForce, LangevinMiddleIntegrator, Platform
import openmm as mm
from openff.toolkit import Molecule
from openmmforcefields.generators import GAFFTemplateGenerator
var=sys.argv[1]; out=f'md/{var}'; os.makedirs(out,exist_ok=True)
P=PDBParser(QUIET=True)
q=P.get_structure('q','structures/2W8Q.pdb')[0]['A']; o=P.get_structure('o','structures/2W8O.pdb')[0]['A']; a=P.get_structure('a','structures/1O04.pdb')[0]['A']
def bb(ch,ids): return [ch[i][n] for i in ids for n in('N','CA','C')]
loc=[i for i in list(range(300,345))+list(range(200,216))]
s=Superimposer(); s.set_atoms(bb(q,loc),bb(o,loc)); R,T=s.rotran; sg=o[340]['SG'].coord@R+T
m={205:169,206:170,283:244,306:268,307:269,308:270,340:302,341:303,339:301}
s=Superimposer(); s.set_atoms([q[i][n] for i in m for n in('N','CA','C')],[a[m[i]][n] for i in m for n in('N','CA','C')]); R2,T2=s.rotran
e306={n:a[268][n].coord@R2+T2 for n in('CG','CD','OE1','OE2')}
nadl=[l for l in open('structures/NAD_from_1O04_in_2W8Q_frame.pdb') if l.startswith('HETATM')]
nadxyz=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in nadl])
prot=[];wat=[];ssa=[]
for l in open('structures/2W8Q.pdb'):
    if l.startswith('ATOM'):
        rn=int(l[22:26]); an=l[12:16].strip()
        if l[16] not in ' A': continue
        l=l[:16]+' '+l[17:]
        if rn==340: l=l[:17]+'CYS'+l[20:]
        if rn==306 and an in e306: l=l[:30]+'%8.3f%8.3f%8.3f'%tuple(e306[an])+l[54:]
        prot.append(l)
        if rn==340 and an=='CB': prot.append('ATOM  %5d  SG  CYS A 340    %8.3f%8.3f%8.3f  1.00 50.00           S\n'%(9999,*sg))
    elif l.startswith('HETATM'):
        x=np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])
        if l[17:20]=='HOH':
            if np.min(np.linalg.norm(nadxyz-x,axis=1))>2.4 and np.linalg.norm(x-sg)>2.6: wat.append(l)
        elif l[17:20]=='SIN': ssa.append(l)
op=np.load('structures/biomt_ops.npy')[1]
def xf(l,ch):
    x=np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])@op[:,:3].T+op[:,3]
    return l[:21]+ch+l[22:30]+'%8.3f%8.3f%8.3f'%tuple(x)+l[54:]
pdb=''.join(prot)+'TER\n'+''.join(xf(l,'B') for l in prot)+'TER\n'+''.join(wat)+''.join(xf(l,'B') for l in wat)+'END\n'
fx=PDBFixer(pdbfile=io.StringIO(pdb))
if var!='WT':
    w={'H180Y':'HIS-180-TYR','P182L':'PRO-182-LEU'}[var]
    fx.applyMutations([w],'A'); fx.applyMutations([w],'B')
fx.findMissingResidues(); fx.missingResidues={}
fx.findMissingAtoms(); fx.addMissingAtoms(); fx.addMissingHydrogens(7.4)
def lig(lines,smi,name):
    blk=''.join(lines)+'END\n'
    mol=Chem.MolFromPDBBlock(blk,removeHs=False,sanitize=False)
    mol=AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(smi),mol)
    Chem.SanitizeMol(mol); mol=Chem.AddHs(mol,addCoords=True); Chem.AssignStereochemistryFrom3D(mol)
    om=Molecule.from_rdkit(mol,allow_undefined_stereo=True); om.name=name
    c=f'md/lig/{name}.sdf'
    if os.path.exists(c):
        cm=Molecule.from_file(c,allow_undefined_stereo=True)
        assert [x.atomic_number for x in cm.atoms]==[x.atomic_number for x in om.atoms]
        om.partial_charges=cm.partial_charges
    else: om.assign_partial_charges('am1bcc'); om.to_file(c,'sdf')
    return om
NAD='NC(=O)c1ccc[n+](c1)C2OC(COP([O-])(=O)OP([O-])(=O)OCC3OC(n4cnc5c(N)ncnc45)C(O)C3O)C(O)C2O'
nad=lig(nadl,NAD,'NAD'); sa=lig(ssa,'O=CCCC(=O)[O-]','SSA')
nad.to_file(f'{out}/NAD.sdf','sdf'); sa.to_file(f'{out}/SSA.sdf','sdf')
mod=app.Modeller(fx.topology,fx.positions)
for om in (nad,sa):
    top=om.to_topology().to_openmm(); xyz=om.conformers[0].m_as('nanometer')
    for r in top.residues(): r.name=om.name; r.id='900'
    mod.add(top,xyz*unit.nanometer)
    x2=(xyz*10)@op[:,:3].T+op[:,3]
    mod.add(top,x2/10*unit.nanometer)
ff=app.ForceField('amber14-all.xml','amber14/tip3p.xml')
ff.registerTemplateGenerator(GAFFTemplateGenerator(molecules=[nad,sa],forcefield='gaff-2.11').generator)
mod.addSolvent(ff,padding=1.0*unit.nanometer,ionicStrength=0.15*unit.molar)
print(var,'atoms',mod.topology.getNumAtoms())
system=ff.createSystem(mod.topology,nonbondedMethod=app.PME,nonbondedCutoff=1.0*unit.nanometer,constraints=app.HBonds,hydrogenMass=3.0*unit.amu)
rest=CustomExternalForce('0.5*k*periodicdistance(x,y,z,x0,y0,z0)^2'); rest.addGlobalParameter('k',1000.0)
for p in 'x0','y0','z0': rest.addPerParticleParameter(p)
pos=mod.positions
free={306,340}
for at in mod.topology.atoms():
    r=at.residue
    if at.element is None or at.element.symbol=='H' or r.name in('HOH','NA','CL'): continue
    if r.name not in('NAD','SSA') and int(r.id) in free and at.name not in('N','CA','C','O'): continue
    rest.addParticle(at.index,pos[at.index].value_in_unit(unit.nanometer))
system.addForce(rest)
app.PDBFile.writeFile(mod.topology,pos,open(f'{out}/topology.pdb','w'),keepIds=True)
open(f'{out}/system.xml','w').write(XmlSerializer.serialize(system))
integ=LangevinMiddleIntegrator(300*unit.kelvin,1/unit.picosecond,0.004*unit.picoseconds)
sim=app.Simulation(mod.topology,system,integ,Platform.getPlatformByName('CUDA'),{'Precision':'mixed'})
sim.context.setPositions(pos); print('E0',sim.context.getState(getEnergy=True).getPotentialEnergy())
sim.minimizeEnergy(maxIterations=3000)
st=sim.context.getState(getPositions=True,getEnergy=True,enforcePeriodicBox=False); print('Emin',st.getPotentialEnergy())
app.PDBFile.writeFile(mod.topology,st.getPositions(),open(f'{out}/min.pdb','w'),keepIds=True)
