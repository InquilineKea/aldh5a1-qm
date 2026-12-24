"""Collect redox/ results into tables (markdown on stdout). Energies in Eh; reaction energies in kcal/mol."""
import json,os,glob,sys
K=627.509; R='redox/'
sp=json.load(open(R+'sp.json')) if os.path.exists(R+'sp.json') else {}
M=['b3lyp-d3bj/def2-svp','b3lyp-d3bj/def2-tzvpd','pbe0-d3bj/def2-tzvpd','wb97x-d3bj/def2-tzvpd','m062x-d3zero/def2-tzvpd','b3lyp-d3bj/def2-svp/eps78.4','b3lyp-d3bj/def2-tzvpd/eps78.4']
MH=['B3LYP/SVP','B3LYP/TZVPD','PBE0/TZVPD','wB97X/TZVPD','M06-2X/TZVPD','B3LYP/SVP e78','B3LYP/TZVPD e78']
def get(t):
    f=R+t+'.opt.json'
    if not os.path.exists(f): return None
    m=json.load(open(f)); e=dict(sp.get(R+t+'.opt.xyz',{})); e['b3lyp-d3bj/def2-svp']=m['energy']; m['E']=e; return m
tags=sorted(os.path.basename(f)[:-9] for f in glob.glob(R+'*.opt.json') if '.scan' not in f and 'pull' not in f)+sorted('small/'+os.path.basename(f)[:-9] for f in glob.glob(R+'small/*.opt.json'))
D={t:get(t) for t in tags}
print('| tag | charge | E(B3LYP-D3BJ/SVP, eps 4) | ZPE | Gvib corr | nimag | lowest cm-1 | converged |'); print('|---|---|---|---|---|---|---|---|')
for t,m in D.items():
    print('| %s | %d | %.6f | %s | %s | %s | %s | %s |'%(t,m['charge'],m['energy'],'%.5f'%m['zpe'] if 'zpe' in m else 'n/a','%.5f'%m['gcorr_vib'] if 'gcorr_vib' in m else 'n/a',m.get('n_imag','n/a'),'%.0f'%m['lowest'][0] if m.get('lowest') else 'n/a',m['converged']))
print('\n| tag | '+' | '.join(MH[1:])+' |'); print('|---|'+'---|'*(len(M)-1))
for t,m in D.items(): print('| %s | '%t+' | '.join('%.6f'%m['E'][k] if m['E'].get(k) is not None else 'missing' for k in M[1:])+' |')
def rxn(name,lhs,rhs):
    need=[x for x in lhs+rhs if D.get(x) is None]
    if need: print('| %s | not available (missing: %s) |'%(name,', '.join(need))+' |'*len(M)); return
    out=[]
    for k in M:
        try: out.append('%.1f'%(K*(sum(D[x]['E'][k] for x in rhs)-sum(D[x]['E'][k] for x in lhs))))
        except (KeyError,TypeError): out.append('n/a')
    nf=lambda S:sum(len(D[x]['frozen']) for x in S)
    try: g='n/a (different frozen sets)' if nf(lhs)!=nf(rhs) else '%.1f'%(K*(sum(D[x]['energy']+D[x]['gcorr_vib'] for x in rhs)-sum(D[x]['energy']+D[x]['gcorr_vib'] for x in lhs)))
    except KeyError: g='n/a'
    print('| %s | '%name+' | '.join(out)+' | '+g+' |')
s=lambda x:'small/'+x
RX=[l.strip().split(';') for l in open(R+'reactions.txt') if l.strip() and not l.startswith('#')]
print('\n| reaction | '+' | '.join(MH)+' | B3LYP/SVP E+Gvib |'); print('|---|'+'---|'*(len(M)+1))
for name,l,r in RX: rxn(name,l.split(),r.split())
