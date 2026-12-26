"""print key distances. usage: dist.py file.xyz [file2.xyz ...]"""
import sys; sys.path.insert(0,'qm'); from common import *
for fn in sys.argv[1:]:
    at,m=load(fn); L=m['labels']; X=np.array([x for s,x in at]); g=lambda l:L.index(l)
    pre=[l.split(':')[0] for l in L if l.endswith(':C1')][-1]
    d=lambda a,b: np.linalg.norm(X[g(a)]-X[g(b)])
    h1=[i for i,l in enumerate(L) if l==pre+':C1-H']
    out=dict(S_C1=d('CYS340:SG',pre+':C1'),S_C3=d('CYS340:SG',pre+':C3'),S_C4N=d('CYS340:SG','NAD:C4N'),
      H1_C4N=min(np.linalg.norm(X[i]-X[g('NAD:C4N')]) for i in h1), C1_O1=d(pre+':C1',pre+':O1'),
      O1_ND2=d(pre+':O1','ASN205:ND2'),O1_N340=d(pre+':O1','CYS340:N'),HGlu_OE2=d('GLU306:OE2-H','GLU306:OE2') if 'GLU306:OE2-H' in L else -1)
    print(fn, m.get('energy',''), ' '.join('%s=%.2f'%kv for kv in out.items()))
