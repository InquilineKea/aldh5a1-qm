"""usage: 06_run_md.py VARIANT NS [SEED]. Restrained NVT -> restraint release NPT -> unrestrained NPT production."""
import sys, time
from openmm import app, unit, XmlSerializer, LangevinMiddleIntegrator, MonteCarloBarostat, Platform
import mdtraj as md
var=sys.argv[1]; ns=float(sys.argv[2]); seed=int(sys.argv[3]) if len(sys.argv)>3 else 1
d=f'md/{var}'; pdb=app.PDBFile(f'{d}/min.pdb'); system=XmlSerializer.deserialize(open(f'{d}/system.xml').read())
system.addForce(MonteCarloBarostat(1*unit.bar,300*unit.kelvin,25))
integ=LangevinMiddleIntegrator(300*unit.kelvin,1/unit.picosecond,0.004*unit.picoseconds); integ.setRandomNumberSeed(seed)
sim=app.Simulation(pdb.topology,system,integ,Platform.getPlatformByName('CUDA'),{'Precision':'mixed'})
sim.context.setPositions(pdb.positions); sim.context.setVelocitiesToTemperature(300*unit.kelvin,seed)
sim.step(25000)                                   # 100 ps, k=1000
for k in (500,200,100,50,20,10,5,0):              # 8 x 50 ps release
    sim.context.setParameter('k',float(k)); sim.step(12500)
solute=[a.index for a in pdb.topology.atoms() if a.residue.name not in('HOH','NA','CL')]
if seed==1: md.load(f'{d}/min.pdb').atom_slice(solute).save(f'{d}/solute.pdb')
tag=f'{d}/prod_s{seed}'
sim.reporters.append(md.reporters.DCDReporter(tag+'.dcd',2500,atomSubset=solute))
sim.reporters.append(app.StateDataReporter(tag+'.log',25000,time=True,potentialEnergy=True,temperature=True,density=True,speed=True))
sim.reporters.append(app.CheckpointReporter(tag+'.chk',250000))
sim.step(int(ns*250000)); print('done',var,seed)
