import sys,json,numpy as np
sys.path.insert(0,'qm')
from common import load
for t in sys.argv[1:]:
    at,m=load('redox/'+t+'.opt.xyz'); X=np.array([x for s,x in at]); S=[i for i,(s,x) in enumerate(at) if s=='S']; O=[i for i,(s,x) in enumerate(at) if s=='O']
    d=lambda i,j: np.linalg.norm(X[i]-X[j])
    out=[t]
    for a in range(len(S)):
        for b in range(a+1,len(S)): out.append('S%d-S%d %.2f'%(S[a],S[b],d(S[a],S[b])))
    for s in S:
        o=min(O,key=lambda k:d(s,k)); out.append('S%d-O%d %.2f'%(s,o,d(s,o)))
    print(' '.join(out))
