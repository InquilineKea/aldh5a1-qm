"""Collect every optimised/frequency structure and every single point of the parent (SSA) calculations into results/*.csv.
Run from the repo root: env/bin/python scripts/collect.py"""
import json,glob,os,csv,argparse
from pathlib import Path
ap=argparse.ArgumentParser()
ap.add_argument("--output-dir", default="results")
a=ap.parse_args(); out=Path(a.output_dir); out.mkdir(parents=True, exist_ok=True)
K=627.5095
rows=[]
for j in sorted(glob.glob('qm/**/*.opt.json',recursive=True)):
    m=json.load(open(j)); fr=m.get('freqs_cm1')
    rows.append(dict(structure=j[:-9],natoms=len(m.get('labels',[])),charge=m.get('charge'),n_frozen=len(m.get('frozen',[])),
        energy_Eh=m.get('energy'),opt_converged=m.get('converged'),has_freq=fr is not None,
        n_neg_modes=None if fr is None else sum(f<0 for f in fr),lowest3_cm1=None if fr is None else ' '.join('%.1f'%f for f in fr[:3]),
        zpe_Eh=m.get('zpe'),gvib_corr_Eh=m.get('gcorr_vib',m.get('gcorr')),hessian=os.path.exists(j[:-9]+'.hessian.npy'),state=m.get('state','')))
w=csv.DictWriter(open(out/'ssa_structures.csv','w'),fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
S={r['structure']:r for r in rows}
sp={}
for f in glob.glob('qm/sp_*.json'):
    for g,v in json.load(open(f)).items():
        if isinstance(v,dict) and 'converged' in v:
            if v.get('converged'): sp.setdefault(g,{})[v['method']]=v['energy']
        elif isinstance(v,dict): [sp.setdefault(g,{}).__setitem__(k,x) for k,x in v.items() if x is not None or k not in sp.get(g,{})]
w=csv.writer(open(out/'ssa_single_points.csv','w')); w.writerow(['geometry','method','energy_Eh'])
for g in sorted(sp):
    for k,e in sp[g].items(): w.writerow([g,k,e])
def prof(name,ref,states):
    out=[]; meths=[k for k in sp.get(ref+'.opt.xyz',{}) if sp[ref+'.opt.xyz'][k] is not None]
    for s in states:
        r=S.get(s,{}); d=dict(profile=name,state=s,n_neg_modes=r.get('n_neg_modes'),lowest3_cm1=r.get('lowest3_cm1'))
        for k in meths:
            e=sp.get(s+'.opt.xyz',{}).get(k); d[k]=None if e is None else round((e-sp[ref+'.opt.xyz'][k])*K,2)
        z0,z=S.get(ref,{}).get('zpe_Eh'),r.get('zpe_Eh'); g0,g=S.get(ref,{}).get('gvib_corr_Eh'),r.get('gvib_corr_Eh')
        d['dZPE']=None if None in (z0,z) else round((z-z0)*K,2); d['dGvib']=None if None in (g0,g) else round((g-g0)*K,2)
        out.append(d)
    return out
P=json.load(open('scripts/profiles.json')); allp=[]
for name,(ref,states) in P.items(): allp+=prof(name,ref,states)
keys=[]; [keys.append(k) for d in allp for k in d if k not in keys]
w=csv.DictWriter(open(out/'ssa_profiles.csv','w'),fieldnames=keys); w.writeheader(); w.writerows(allp)
for d in allp: print({k:v for k,v in d.items() if v is not None})
