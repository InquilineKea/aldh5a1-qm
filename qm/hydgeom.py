import sys,json,numpy as np
IDX=[int(v) for v in sys.argv[2].split(",")] if len(sys.argv)>2 else [59,56,60,18]
f=sys.argv[1]; L=open(f).read().split('\n'); n=int(L[0]); fr=[L[i:i+n+2] for i in range(0,len(L)-1,n+2)]
for k in ([0,len(fr)-1] if len(fr)>1 else [0]):
    x=np.array([l.split()[1:4] for l in fr[k][2:2+n]],float); d=lambda a,b: np.linalg.norm(x[a]-x[b])
    lab=json.load(open(sys.argv[3] if len(sys.argv)>3 else 'qm/hyd/TI_guess.json'))['labels']; I=lab.index
    print(k,fr[k][1][:50],'Ow-C %.2f Hw-OE2 %.2f Hw-Ow %.2f S-C %.2f C-O3 %.2f'%(d(*IDX[:2]),d(*IDX[2:4]),d(IDX[2],IDX[0]),d(I('CYS340:SG'),IDX[1]),d(IDX[1],I('SSA:O3'))))
