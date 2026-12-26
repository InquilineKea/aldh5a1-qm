"""comma list of scan targets from the current A-B distance (rounded) down to END. usage: scan_vals.py X.xyz LABA LABB END [coarse_step fine_step switch]
coarse steps until SWITCH, fine steps below it."""
import sys; sys.path.insert(0,'qm'); from common import *
at,m=load(sys.argv[1]); L=m['labels']; a,b=L.index(sys.argv[2]),L.index(sys.argv[3]); end=float(sys.argv[4])
cs,fs,sw=(float(x) for x in sys.argv[5:8]) if len(sys.argv)>5 else (0.25,0.15,2.8)
d=np.linalg.norm(at[a][1]-at[b][1]); v=[round(d,2)]
while v[-1]-1e-6>end:
    s=cs if v[-1]>sw+1e-6 else fs; v.append(round(max(end,v[-1]-s),2))
print(f'{a} {b} '+','.join('%.2f'%x for x in v))
