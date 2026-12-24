"""usage: freeze.py IN.xyz OUT.xyz LABEL...  -> copy geometry with the named atoms ADDED to the frozen list at their current positions (model variant)"""
import sys; sys.path.insert(0,'qm'); from common import *
at,meta=load(sys.argv[1]); L=meta['labels']; add=[L.index(l) for l in sys.argv[3:]]
meta['frozen']=sorted(set(meta['frozen'])|set(add)); meta['variant']='anchored at covalent-complex position:'+','.join(sys.argv[3:])
for k in('energy','converged','wall_s'): meta.pop(k,None)
save(sys.argv[2],at,meta,'variant '+meta['variant']); print(len(meta['frozen']),'frozen')
