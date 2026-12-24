"""key distances along a geomeTRIC trajectory. usage: watch.py LABELS.json TRAJ_optim.xyz [every]"""
import sys,json,numpy as np
m=json.load(open(sys.argv[1])); L=m['labels']; ev=int(sys.argv[3]) if len(sys.argv)>3 else 1
T=open(sys.argv[2]).read().split('\n'); n=int(T[0]); fr=[]
for k in range(0,len(T)-n-1,n+2): fr.append((T[k+1],np.array([l.split()[1:4] for l in T[k+2:k+2+n]],float)))
pre=[l.split(':')[0] for l in L if l.endswith(':C1')][-1]; g=L.index
for k,(c,X) in enumerate(fr):
    if k%ev and k!=len(fr)-1: continue
    d=lambda a,b: np.linalg.norm(X[g(a)]-X[g(b)])
    h=min(np.linalg.norm(X[i]-X[g('NAD:C4N')]) for i,l in enumerate(L) if l==pre+':C1-H')
    print(k,c.split()[-1] if c else '', 'S-C1 %.2f S-C3 %.2f S-C4N %.2f H1-C4N %.2f O1-N340 %.2f'%(d('CYS340:SG',pre+':C1'),d('CYS340:SG',pre+':C3'),d('CYS340:SG','NAD:C4N'),h,d(pre+':O1','CYS340:N')))
