"""Resumable version of 06_run_md.py (same system, integrator, equilibration protocol and output intervals).
usage: 06c_run_md_resumable.py VARIANT NS [SEED]
Differences from 06_run_md.py: (i) full-system DCD frame every 500000 steps (2 ns) for carving with waters;
(ii) checkpoint every 100 ps, written atomically; (iii) if md/VARIANT/prod_sSEED.chk exists the run CONTINUES from it
(no re-equilibration), writing trajectory parts listed in prod_sSEED.parts.json; frames written after the last checkpoint of an
interrupted part are discarded; (iv) on completion the parts are merged into prod_sSEED.dcd / prod_sSEED_full.dcd.
Steps are counted from the start of equilibration (125000 steps = 0.5 ns), production frame i is at step 125000+(i+1)*2500."""
import sys, os, json
from openmm import app, unit, XmlSerializer, LangevinMiddleIntegrator, MonteCarloBarostat, Platform
import mdtraj as md
var=sys.argv[1]; ns=float(sys.argv[2]); seed=int(sys.argv[3]) if len(sys.argv)>3 else 1
d=f'md/{var}'; tag=f'{d}/prod_s{seed}'; EQ=125000; total=EQ+int(ns*250000)
pdb=app.PDBFile(f'{d}/min.pdb'); system=XmlSerializer.deserialize(open(f'{d}/system.xml').read())
system.addForce(MonteCarloBarostat(1*unit.bar,300*unit.kelvin,25))
integ=LangevinMiddleIntegrator(300*unit.kelvin,1/unit.picosecond,0.004*unit.picoseconds); integ.setRandomNumberSeed(seed)
sim=app.Simulation(pdb.topology,system,integ,Platform.getPlatformByName('CUDA'),{'Precision':'mixed'})
solute=[a.index for a in pdb.topology.atoms() if a.residue.name not in('HOH','NA','CL')]
pj=tag+'.parts.json'
if os.path.exists(tag+'.chk'):
    sim.loadCheckpoint(tag+'.chk'); S=sim.currentStep; assert S>=EQ and S%2500==0, S
    assert sim.context.getParameter('k')==0.0
    if os.path.exists(pj): parts=json.load(open(pj))
    else:   # run started by 06_run_md.py / 06b: its files become part 0
        os.rename(tag+'.dcd',tag+'.part0.dcd'); parts=[{'dcd':tag+'.part0.dcd','full':None,'start':EQ}]
        if os.path.exists(tag+'_full.dcd'): os.rename(tag+'_full.dcd',tag+'_full.part0.dcd'); parts[0]['full']=tag+'_full.part0.dcd'
    parts[-1]['end']=S          # frames of the interrupted part beyond the checkpoint are discarded at merge
    print('resuming',var,seed,'at step',S,'= production ns',(S-EQ)/250000,flush=True)
else:
    sim.context.setPositions(pdb.positions); sim.context.setVelocitiesToTemperature(300*unit.kelvin,seed)
    sim.step(25000)                                   # 100 ps, k=1000
    for k in (500,200,100,50,20,10,5,0):              # 8 x 50 ps release
        sim.context.setParameter('k',float(k)); sim.step(12500)
    if seed==1: md.load(f'{d}/min.pdb').atom_slice(solute).save(f'{d}/solute.pdb')
    parts=[]; S=sim.currentStep; assert S==EQ
n=len(parts); parts.append({'dcd':f'{tag}.part{n}.dcd','full':f'{tag}_full.part{n}.dcd','start':S})
json.dump(parts,open(pj,'w'))
class AtomicCheckpoint:
    def __init__(s,fn,iv): s.fn=fn; s.iv=iv
    def describeNextReport(s,sim): return (s.iv-sim.currentStep%s.iv,False,False,False,False,None)
    def report(s,sim,state):
        sim.saveCheckpoint(s.fn+'.tmp'); os.replace(s.fn+'.tmp',s.fn)
sim.reporters.append(md.reporters.DCDReporter(parts[-1]['dcd'],2500,atomSubset=solute))
sim.reporters.append(md.reporters.DCDReporter(parts[-1]['full'],500000))
sim.reporters.append(app.StateDataReporter(tag+'.log',25000,time=True,potentialEnergy=True,temperature=True,density=True,speed=True,append=os.path.exists(tag+'.log')))
sim.reporters.append(AtomicCheckpoint(tag+'.chk',25000))
sim.step(total-S)
for r in sim.reporters[:2]: r.close()
parts[-1]['end']=total; json.dump(parts,open(pj,'w'))
# merge parts
stop=md.load(f'{d}/solute.pdb').topology; ftop=md.Topology.from_openmm(pdb.topology)
def merge(key,top,stride,out):
    tr=[]
    for p in parts:
        if not p[key] or not os.path.exists(p[key]): continue
        first=(p['start']//stride+1)*stride; nfr=(p['end']-first)//stride+1
        if nfr<=0: continue
        t=md.load(p[key],top=top); assert t.n_frames>=nfr,(p,t.n_frames,nfr); tr.append(t[:nfr])
    t=md.join(tr); t.save_dcd(out); return t.n_frames
print('merged frames',merge('dcd',stop,2500,tag+'.dcd'),merge('full',ftop,500000,tag+'_full.dcd'))
print('done',var,seed)
