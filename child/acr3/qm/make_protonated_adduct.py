"""Build the C2-protonated Michael adduct from the enolate adduct: move the Glu306 OE2 proton onto the enal C2
(1.10 A, along the C1-C2-C3 plane normal on the side facing Glu306 OE2). Charge unchanged (thioether aldehyde + Glu306 carboxylate).
usage: make_protonated_adduct.py ENOLATE.opt.xyz OUT.xyz [RESNAME=ACR]"""
import sys; sys.path.insert(0,'qm'); from common import *
at,m=load(sys.argv[1]); R=sys.argv[3] if len(sys.argv)>3 else 'ACR'; L=m['labels']; X=np.array([x for s,x in at])
h,oe2,c1,c2,c3=[L.index(l) for l in ('GLU306:OE2-H','GLU306:OE2',R+':C1',R+':C2',R+':C3')]
nrm=np.cross(X[c1]-X[c2],X[c3]-X[c2]); nrm/=np.linalg.norm(nrm)
if nrm@(X[oe2]-X[c2])<0: nrm=-nrm
X[h]=X[c2]+1.10*nrm
for k in ('energy','freqs_cm1','imag_mode','lowest_mode','n_imag','lowest','zpe','gcorr_vib','converged','hessian_method','freq_scf_energy','wall_s'): m.pop(k,None)
m['state']='Michael adduct protonated at C2 / Glu306 carboxylate'; m['built_from']=sys.argv[1]
save(sys.argv[2],[(s,X[i]) for i,(s,_) in enumerate(at)],m,'C2-protonated Michael adduct start'); print('C2...OE2 %.2f'%np.linalg.norm(X[c2]-X[oe2]))
