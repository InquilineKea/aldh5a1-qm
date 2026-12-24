"""Write QM-carving snapshots.  usage: snapshots.py VARIANT [SEED=1]
 snapshots/VARIANT_sSEED_fNNNN.pdb      solute only (protein dimer + 2 NAD + 2 SSA), from the 10-ps solute trajectory,
                                        6 frames at 2,4,6,8,10,12 ns of production (NNNN = 199,399,...,1199)
 snapshots/VARIANT_sSEED_fNNNN_wat.pdb  solute + waters with O within 12 A of either Cys340 SG, from the full-system frames
                                        (prod_sSEED_full.dcd), which fall at 1.5,3.5,...,11.5 ns (NNNN = 149,349,...,1149) because the
                                        reporter counts steps from the start of equilibration (0.5 ns).
NNNN = 0-based frame index in prod_sSEED.dcd; frame i is at (i+1)*10 ps of production.
Molecules are re-imaged so the complex is whole. Files keep the atom/residue naming and ordering of md/VARIANT/min.pdb,
so scripts/07_carve.py reads them directly."""
import sys, os, numpy as np, mdtraj as md
from openmm import app, unit
var=sys.argv[1]; seed=int(sys.argv[2]) if len(sys.argv)>2 else 1; d=f'md/{var}'; os.makedirs('snapshots',exist_ok=True)
pdb=app.PDBFile(f'{d}/min.pdb'); top=pdb.topology
full=md.load(f'{d}/prod_s{seed}_full.dcd',top=md.Topology.from_openmm(top))
sol=md.load(f'{d}/prod_s{seed}.dcd',top=f'{d}/solute.pdb')
atoms=list(top.atoms()); res=list(top.residues()); chains=list(top.chains())
solute=np.array([a.index for a in atoms if a.residue.name not in('HOH','NA','CL')])
mols=[]  # molecule atom groups: protein chains; ligand = heavy residue + its H residue (consecutive chains)
lig=[np.array([a.index for a in r.atoms()]) for r in res if r.name in('NAD','SSA')]
prot=[np.array([a.index for a in c.atoms()]) for c in chains[:2]]
ligm=[np.concatenate(lig[i:i+2]) for i in range(0,8,2)]   # NAD_A, NAD_B, SSA_A, SSA_B
sg=[[a.index for a in c.atoms() if a.residue.id=='340' and a.name=='SG'][0] for c in chains[:2]]
wat=[np.array([a.index for a in r.atoms()]) for r in res if r.name=='HOH']; wO=np.array([w[0] for w in wat])
rows=[]
for k in range(full.n_frames):
    fi=(k+1)*200-51; X=full.xyz[k].copy(); L=full.unitcell_lengths[k]
    def re(idx,anchor): X[idx]-=np.round((X[idx].mean(0)-anchor)/L)*L
    re(prot[1],X[prot[0]].mean(0))
    for m,s in zip(ligm,(0,1,0,1)): re(m,X[sg[s]])
    # consistency with the solute trajectory frame (same step): compare internal geometry of chain A
    ca=[a.index for a in atoms if a.name=='CA' and a.residue.chain.index==0]
    dev=np.abs((X[ca]-X[ca][0])-(sol.xyz[fi][ca]-sol.xyz[fi][ca][0])).max(); assert dev<2e-3,dev
    keepw=[]
    for s in (0,1):
        dv=X[wO]-X[sg[s]]; sh=np.round(dv/L)*L; near=np.where(np.linalg.norm(dv-sh,axis=1)<1.2)[0]
        for j in near:
            if j not in [q for q,_ in keepw]: keepw.append((j,sh[j]))
    for j,sh in keepw: X[wat[j]]-=sh
    mod=app.Modeller(top,[tuple(x) for x in X]*unit.nanometer); keep=set(solute)|{i for j,_ in keepw for i in wat[j]}
    mod.delete([a for a in mod.topology.atoms() if a.index not in keep])
    app.PDBFile.writeFile(mod.topology,mod.positions,open(f'snapshots/{var}_s{seed}_f{fi:04d}_wat.pdb','w'),keepIds=True)
    rows.append((var,seed,fi,(fi+1)*0.01,'solute+water',len(keepw))); print(rows[-1],flush=True)
smod=app.Modeller(top,pdb.positions); smod.delete([a for a in smod.topology.atoms() if a.index not in set(solute)])
for fi in range(199,min(sol.n_frames,1200),200):
    X=np.zeros((len(atoms),3)); X[solute]=sol.xyz[fi]; L=sol.unitcell_lengths[fi]   # solute-trajectory atom j = full-system atom solute[j]
    def re(idx,anchor): X[idx]-=np.round((X[idx].mean(0)-anchor)/L)*L
    re(prot[1],X[prot[0]].mean(0))
    for m,s in zip(ligm,(0,1,0,1)): re(m,X[sg[s]])
    X=X[solute]
    app.PDBFile.writeFile(smod.topology,[tuple(x) for x in X]*unit.nanometer,open(f'snapshots/{var}_s{seed}_f{fi:04d}.pdb','w'),keepIds=True)
    rows.append((var,seed,fi,(fi+1)*0.01,'solute',0)); print(rows[-1],flush=True)
new=not os.path.exists('snapshots/index.csv')
with open('snapshots/index.csv','a') as f:
    if new: f.write('variant,seed,frame_index_0based,production_time_ns,content,n_waters\n')
    for r in rows: f.write('%s,%d,%d,%.2f,%s,%d\n'%r)
