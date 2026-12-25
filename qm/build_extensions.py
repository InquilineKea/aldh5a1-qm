"""Reproducible water-relay and anchor-detachment starting guesses.
Coordinates are modelled seeds, not minima or evidence of a reaction pathway.
Run from the repo root: env/bin/python qm/build_extensions.py
"""
from pathlib import Path
import sys
import json
import numpy as np
sys.path.insert(0, 'qm')
from common import load, save, input_metadata

OUT = Path('qm/extensions')
OUT.mkdir(exist_ok=True)

def unit(v):
    return v / np.linalg.norm(v)

def perpendicular(v):
    axis = np.eye(3)[np.argmin(abs(unit(v)))]
    return unit(np.cross(v, axis))

def append(at, m, symbol, x, label, frozen=False):
    i = len(at); at.append((symbol, np.asarray(x, float))); m['labels'].append(label)
    if frozen: m['frozen'].append(i)
    return i

def fresh(path):
    at, m = load(path)
    m = input_metadata(m)
    m['frozen'] = list(m['frozen']); m['labels'] = list(m['labels'])
    m['source'] = path; m['status'] = 'modelled_starting_guess'
    return at, m

def waters(at, m, donor, acceptor, n, donor_h=None):
    """Search bridge offsets; avoid heavy-atom clashes, orient donor Hs along relay."""
    d, a = at[donor][1], at[acceptor][1]
    axis = unit(a-d); u = perpendicular(axis); v = np.cross(axis, u)
    heavy = np.array([x for i, (s, x) in enumerate(at) if s != 'H' and i not in (donor, acceptor)])
    best = None
    seeds = []
    for radius in (0., .35, .7, 1.0, 1.4, 1.8, 2.2):
        for phi in np.linspace(0, 2*np.pi, 24, endpoint=False):
            pts = [d+(a-d)*t + radius*np.sin(np.pi*t)*(np.cos(phi)*u+np.sin(phi)*v)
                   for t in np.linspace(0,1,n+2)[1:-1]]
            seeds.append(np.array(pts).reshape(-1))
            distances = np.linalg.norm(np.array(pts)[:,None]-heavy[None,:],axis=2)
            score = np.square(np.maximum(2.35-distances,0)).sum() + .02*radius**2
            for k, pos in enumerate(pts):
                toward = unit((pts[k+1] if k+1<n else a)-pos)
                hp = pos + .98*toward
                for i,(symbol,x) in enumerate(at):
                    if i not in (donor,acceptor,donor_h):
                        minimum = 1.35 if symbol=='H' else 1.55
                        score += 5*max(minimum-np.linalg.norm(hp-x),0)**2
            if at[acceptor][0]=='C':
                hp = a + 1.10*unit(pts[-1]-a)
                for i,(symbol,x) in enumerate(at):
                    if i!=acceptor:
                        minimum=1.45 if symbol=='H' else 1.6
                        score += 10*max(minimum-np.linalg.norm(hp-x),0)**2
            if best is None or score < best[0]: best = score, pts
    from scipy.optimize import minimize
    fixed_h = np.array([x for i,(symbol,x) in enumerate(at)
                        if symbol=='H' and i!=donor_h and m['labels'][i] not in ('GLU306:OE2-H','CYS340:SG-H')])
    def objective(flat):
        points=flat.reshape(n,3)
        dd=np.linalg.norm(points[:,None]-heavy[None,:],axis=2)
        penalty=40*np.square(np.maximum(2.45-dd,0)).sum()
        chain=np.vstack([d,points,a]);lengths=np.linalg.norm(np.diff(chain,axis=0),axis=1)
        desired=np.full(n+1,2.85)
        if at[donor][0]=='S':desired[0]=3.2
        if at[acceptor][0]=='S':desired[-1]=3.2
        penalty+=3*np.square(lengths-desired).sum()
        for k,pos in enumerate(points):
            hp=pos+.98*unit(chain[k+2]-pos)
            penalty+=10*np.square(np.maximum(1.4-np.linalg.norm(fixed_h-hp,axis=1),0)).sum()
        if at[acceptor][0]=='C':
            hp=a+1.10*unit(points[-1]-a)
            penalty+=20*np.square(np.maximum(1.5-np.linalg.norm(fixed_h-hp,axis=1),0)).sum()
        return float(penalty)
    if donor_h is None:
        starts=[np.array(best[1]).reshape(-1)]
    else:
        starts=sorted(seeds,key=objective)[:8]
    refined=min((minimize(objective,start,method='L-BFGS-B',options={'maxiter':300}) for start in starts),
                key=lambda result: result.fun)
    pts=list(refined.x.reshape(n,3));indices=[]
    for k, pos in enumerate(pts):
        toward = unit((pts[k+1] if k+1<n else a)-pos)
        w = perpendicular(toward)
        # Pick the second hydrogen orientation with the largest nearest-atom distance.
        candidates=[pos+.98*(np.cos(np.deg2rad(104.5))*toward+
                     np.sin(np.deg2rad(104.5))*(np.cos(phi)*w+np.sin(phi)*np.cross(toward,w)))
                    for phi in np.linspace(0,2*np.pi,24,endpoint=False)]
        h2=max(candidates,key=lambda x: min(np.linalg.norm(x-y) for _,y in at))
        o=append(at,m,'O',pos,f'BR{k+1}:O')
        h=append(at,m,'H',pos+.98*toward,f'BR{k+1}:H1')
        append(at,m,'H',h2,f'BR{k+1}:H2')
        indices.append((o,h))
    m['bridge_placement']={'waters':n,'method':'offset search with heavy-atom clash penalty',
                           'score':float(objective(refined.x)),'experimentally_resolved':False,
                           'refinement':'geometric clash penalty only, not a physical energy',
                           'refinement_starts':len(starts)}
    return indices

def write_pair(name, at, m, moves):
    m['proton_relay']=moves
    save(str(OUT/(name+'.R.xyz')),at,m,'MODELLED relay reactant seed; not optimised')
    prod=[(s,x.copy()) for s,x in at]
    for move in moves:
        h,d,a=move['h'],move['donor'],move['acceptor']
        prod[h]=('H',at[a][1]+move['product_bond']*unit(at[h][1]-at[a][1]))
    pm=dict(m);pm['state']=m['product_state']
    save(str(OUT/(name+'.P.xyz')),prod,pm,'MODELLED relay product seed; not optimised')
    return {'name':name,'input':str(OUT/(name+'.R.xyz')),
            'product':str(OUT/(name+'.P.xyz')),'moves':moves,'charge':m['charge'],'natoms':len(at)}

jobs=[]
at,m=fresh('qm/ssa_R/dft/aRC_SH.opt.xyz')
large,lm=load('qm/WT_xtal_M.xyz')
# Extend the Glu306 cap to CB so its side-chain rotamer can relax.
i=m['labels'].index('GLU306:CG-cap'); j=lm['labels'].index('GLU306:CB')
at[i]=large[j];m['labels'][i]='GLU306:CB';m['frozen'].remove(m['labels'].index('GLU306:CG'))
for label in ('GLU306:CB-H','GLU306:CB-cap'):
    for j,l in enumerate(lm['labels']):
        if l==label: append(at,m,large[j][0],large[j][1],label,frozen=label.endswith('-cap'))
d=m['labels'].index('CYS340:SG'); h=m['labels'].index('CYS340:SG-H'); a=m['labels'].index('GLU306:OE2')
[(o,wh)]=waters(at,m,d,a,1)
at[h]=('H',at[d][1]+1.35*unit(at[o][1]-at[d][1]))
m.update(state='Cys340-SH / Glu306(-), NAD+, SSA(-), one modelled bridging water',
         product_state='Cys340-S(-) / Glu306-H, NAD+, SSA(-), one modelled bridging water')
jobs.append(write_pair('cys_relay',at,m,[{'h':h,'donor':d,'acceptor':o,'reactant_bond':1.35,'product_bond':.98},
                                      {'h':wh,'donor':o,'acceptor':a,'reactant_bond':.98,'product_bond':.98}]))

for name, path, substrate, n in [
    ('hne_c2_relay','child/hne2/run2/MICHen.opt.xyz','HNE',2),
    ('acr_c2_relay','child/acr3/runs/ACR_14.rev.opt.xyz','ACR',2)]:
    at,m=fresh(path);d=m['labels'].index('GLU306:OE2');h=m['labels'].index('GLU306:OE2-H');a=m['labels'].index(substrate+':C2')
    bridge=waters(at,m,d,a,n);at[h]=('H',at[d][1]+.98*unit(at[bridge[0][0]][1]-at[d][1]))
    moves=[{'h':h,'donor':d,'acceptor':bridge[0][0],'reactant_bond':.98,'product_bond':.98}]
    for k,(o,wh) in enumerate(bridge):
        moves.append({'h':wh,'donor':o,'acceptor':bridge[k+1][0] if k+1<n else a,
                      'reactant_bond':.98,'product_bond':.98 if k+1<n else 1.10})
    m.update(state=substrate+' Michael enolate / Glu306-H, two modelled relay waters',
             product_state=substrate+' C2-protonated Michael adduct / Glu306(-), two relay waters')
    jobs.append(write_pair(name,at,m,moves))

at,m=fresh('qm/hyd/dft/CHY.rev.opt.xyz')
large,lm=load('qm/region/aTHA_M.xyz')
for prefix in ('ARG213:','ARG334:','SER498:','CYS342:'):
    for j,l in enumerate(lm['labels']):
        if l.startswith(prefix):
            append(at,m,large[j][0],large[j][1],l,frozen=l.endswith('-cap') or l in ('ARG213:CD','ARG334:CD','SER498:CB','CYS342:CB'))
m['frozen'].remove(m['labels'].index('SSA:C1'))
m['charge']=0
m['state']='Hydrolysis product monoanion / Cys340(-) / Glu306-H; Arg213(+), Arg334(+), Ser498 and Cys342; NADH omitted'
m['source'] += ' + capped anchors from qm/region/aTHA_M.xyz; no protein/solvent sampling'
m['product_atoms']=[i for i,l in enumerate(m['labels']) if l.startswith('SSA:') or l in ('WAT:O','WAT:H1')]
m['detachment_coordinates']=[[m['labels'].index('SSA:C1'),m['labels'].index(l)] for l in ('ARG213:CZ','ARG334:CZ')]
save(str(OUT/'product_anchors.R.xyz'),at,m,'MODELLED local product-detachment seed; no release free energy')
jobs.append({'name':'product_anchors','input':str(OUT/'product_anchors.R.xyz'),'natoms':len(at),'charge':m['charge'],
             'coordinates':m['detachment_coordinates'],'scope':'local anchor detachment, not off-rate'})
# The hydrolysis water is now part of succinate; add a separate relay water.
d=m['labels'].index('GLU306:OE2'); h=m['labels'].index('WAT:H2'); a=m['labels'].index('CYS340:SG')
[(o,wh)]=waters(at,m,d,a,1,donor_h=h)
at[h]=('H',at[d][1]+.98*unit(at[o][1]-at[d][1]))
m.update(state='Hydrolysis product monoanion / Cys340(-) / Glu306-H; anchors and one added relay water; NADH omitted',
         product_state='Hydrolysis product monoanion / Cys340-SH / Glu306(-); identical anchors and relay water; NADH omitted')
m['source'] += '; separate modelled water for Glu306-to-Cys340 proton return'
jobs.append(write_pair('product_relay',at,m,[{'h':h,'donor':d,'acceptor':o,'reactant_bond':.98,'product_bond':.98},
                                            {'h':wh,'donor':o,'acceptor':a,'reactant_bond':.98,'product_bond':1.35}]))
(OUT/'models.json').write_text(json.dumps(jobs,indent=2)+'\n')
for j in jobs:print(j['name'],j['natoms'],'atoms, charge',j['charge'])
