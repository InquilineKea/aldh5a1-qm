"""usage: unfreeze.py IN.xyz OUT.xyz LABEL...  -> copy geometry with the named atoms removed from the frozen list (model variant)"""
import sys; sys.path.insert(0,'qm'); from common import *
at,meta=load(sys.argv[1]); L=meta['labels']; rm=[L.index(l) for l in sys.argv[3:]]
meta['frozen']=[i for i in meta['frozen'] if i not in rm]; meta['variant']='unfrozen:'+','.join(sys.argv[3:])
for k in('energy','converged','wall_s'): meta.pop(k,None)
save(sys.argv[2],at,meta,'variant '+meta['variant']); print(len(meta['frozen']),'frozen')
