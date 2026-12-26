"""Collect energies, thermal corrections, frequencies, key distances and single points into Markdown tables. usage: make_table.py REF.opt.xyz 'label=file' ..."""
import sys; sys.path.insert(0,'qm'); from common import *
K=627.509; ref=sys.argv[1]
def rec(fn):
    at,m=load(fn); L=m['labels']; X=np.array([x for s,x in at]); R=[l.split(':')[0] for l in L if l.endswith(':C1-H')][0]
    g=lambda a,b: np.linalg.norm(X[L.index(a)]-X[L.index(b)])
    d=dict(SC1=g('CYS340:SG',R+':C1'),SC3=g('CYS340:SG',R+':C3'),SC4N=g('CYS340:SG','NAD:C4N'),HC4N=g(R+':C1-H','NAD:C4N'),CO=g(R+':C1',R+':O1'),OND2=g(R+':O1','ASN205:ND2'),ON=g(R+':O1','CYS340:N'))
    sp=json.load(open(fn.replace('.xyz','.sp.json'))) if os.path.exists(fn.replace('.xyz','.sp.json')) else {}
    return m,d,sp
m0,d0,sp0=rec(ref); rows=[a.split('=',1) for a in sys.argv[2:]]
print('| structure | file | E(B3LYP-D3BJ/SVP) / Eh | dE | ZPE / Eh | Gvib corr / Eh | d(E+ZPE) | d(E+Gvib) | n_imag | lowest freqs / cm-1 | Hessian |\n|---|---|---|---|---|---|---|---|---|---|---|')
for lab,fn in rows:
    m,d,sp=rec(fn); f=m.get('freqs_cm1'); z=lambda k: ('%.6f'%m[k]) if k in m else 'n/a'
    dz=('%.2f'%((m['energy']+m['zpe']-m0['energy']-m0['zpe'])*K)) if 'zpe' in m and 'zpe' in m0 else 'n/a'
    dg=('%.2f'%((m['energy']+m['gcorr_vib']-m0['energy']-m0['gcorr_vib'])*K)) if 'zpe' in m and 'zpe' in m0 else 'n/a'
    print('| %s | %s | %.8f | %.2f | %s | %s | %s | %s | %s | %s | %s |'%(lab,os.path.basename(fn),m['energy'],(m['energy']-m0['energy'])*K,z('zpe'),z('gcorr_vib'),dz,dg,m.get('n_imag','n/a'),', '.join('%.0f'%x for x in f[:3]) if f else 'not computed',m.get('hessian_method','-')))
print('\n| structure | S-C1 | S-C3 | S-C4N(NAD) | H(C1)-C4N | C1-O1 | O1-Asn205 ND2 | O1-Cys340 N |\n|---|---|---|---|---|---|---|---|')
for lab,fn in rows:
    m,d,sp=rec(fn); print('| %s | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f |'%(lab,d['SC1'],d['SC3'],d['SC4N'],d['HC4N'],d['CO'],d['OND2'],d['ON']))
keys=sorted(sp0)
if keys:
    print('\n| structure | '+' | '.join(k+' / Eh | dE' for k in keys)+' |\n|---|'+'---|---|'*len(keys))
    for lab,fn in rows:
        m,d,sp=rec(fn); print('| %s | '%lab+' | '.join(('%.8f | %.2f'%(sp[k]['energy'],(sp[k]['energy']-sp0[k]['energy'])*K)) if k in sp else 'n/a | n/a' for k in keys)+' |')
