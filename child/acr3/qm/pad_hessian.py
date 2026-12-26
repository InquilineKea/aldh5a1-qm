"""Pad an acrolein-cluster Cartesian Hessian (3N x 3N) to a homologue built by qm/build_enal.py (same atom order, new
atoms appended): old blocks kept, new atoms get a diagonal guess (Eh/Bohr^2). Initial TS-search Hessian guess only.
usage: pad_hessian.py ACR.hessian.npy NATOMS_NEW OUT.npy [diag=0.4]"""
import sys, numpy as np
H=np.load(sys.argv[1]); n=int(sys.argv[2]); d=float(sys.argv[4]) if len(sys.argv)>4 else 0.4
if H.ndim==4: m=H.shape[0]; H=H.transpose(0,2,1,3).reshape(3*m,3*m)
m=H.shape[0]//3; P=np.eye(3*n)*d; P[:3*m,:3*m]=H; np.save(sys.argv[3],P); print('padded',H.shape,'->',P.shape)
