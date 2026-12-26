"""Rotate the added methyl about C3-C4; starting-guess repair only."""
import sys
sys.path.insert(0,'qm')
from common import *
at,m=load(sys.argv[1]);X=np.array([x for s,x in at]);L=m['labels'];c3=L.index('CRO:C3');c4=L.index('CRO:C4');u=X[c4]-X[c3];u/=np.linalg.norm(u)
t=np.radians(float(sys.argv[2]));hs=[i for i,l in enumerate(L) if l=='CRO:C4-H']
for i in hs:
 v=X[i]-X[c4];X[i]=X[c4]+v*np.cos(t)+np.cross(u,v)*np.sin(t)+u*np.dot(u,v)*(1-np.cos(t))
m={q:m[q] for q in ('charge','frozen','labels','source','state','pose') if q in m};m['methyl_rotation_degrees']=float(sys.argv[2]);m['built_from']=sys.argv[1]
save(sys.argv[3],[(s,X[i]) for i,(s,x) in enumerate(at)],m)
