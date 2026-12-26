"""Frozen-atom transition-state optimisation: P-RFO (eigenvector following, Bofill Hessian update) in the Cartesian
coordinates of the non-frozen atoms. Written because geomeTRIC's TS optimiser (RS-P-RFO) refuses constraints, so it
cannot be used with the frozen cap atoms of the cluster model.
usage: run_ts_cart.py GUESS.opt.xyz TAG --hess GUESS.hessian.npy [--maxsteps 60] [--xc XC] [--trust 0.10]
The Hessian is the full 3N x 3N Cartesian Hessian (Hartree/Bohr^2) from qm/run_freq.py. Convergence (active atoms):
max|g| < 4.5e-4 and rms g < 3.0e-4 Eh/Bohr (Gaussian default force criteria). Writes TAG_optim.xyz, TAG.opt.xyz/json."""
import sys,argparse,time; sys.path.insert(0,'qm'); from common import *
ap=argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('tag'); ap.add_argument('--hess',required=True)
ap.add_argument('--maxsteps',type=int,default=60); ap.add_argument('--xc',default='b3lyp-d3bj'); ap.add_argument('--trust',type=float,default=0.10)
a=ap.parse_args(); at,meta=load(a.inp); n=len(at); B=1.8897261246
for k in ('energy','freqs_cm1','imag_mode','lowest_mode','n_imag','lowest','zpe','gcorr_vib','converged','hessian_method','freq_scf_energy'): meta.pop(k,None)
act=[i for i in range(n) if i not in set(meta['frozen'])]; ix=np.array([3*i+k for i in act for k in range(3)])
H=np.load(a.hess); H=H.reshape(n,n,3,3).transpose(0,2,1,3).reshape(3*n,3*n) if H.ndim==4 else H
H=H[np.ix_(ix,ix)]; H=(H+H.T)/2
sym=[s for s,x in at]; X=np.array([x for s,x in at])*B; dm=None; t0=time.time()
def eg(X):
    global dm
    g=[(s,X[i]/B) for i,s in enumerate(sym)]; mf=make_mf(g,meta['charge'],a.xc,log=a.tag+'.pyscf.log')
    e=float(mf.kernel(dm0=dm)) if dm is not None else float(mf.kernel()); dm=mf.make_rdm1()
    G=mf.nuc_grad_method().kernel()
    try: G=G.get()
    except AttributeError: pass
    free_gpu(); return e,np.asarray(G).reshape(-1)[ix]
def step(H,g,vprev,trust):
    b,V=np.linalg.eigh(H)
    k=0 if vprev is None else int(np.argmax(abs(V.T@vprev)))
    F=V.T@g; oth=[i for i in range(len(b)) if i!=k]
    lp=0.5*b[k]+0.5*np.sqrt(b[k]**2+4*F[k]**2)           # maximise along the followed mode
    A=np.zeros((len(oth)+1,)*2); A[:-1,:-1]=np.diag(b[oth]); A[:-1,-1]=F[oth]; A[-1,:-1]=F[oth]
    ln=np.linalg.eigvalsh(A)[0]                            # minimise along all others
    s=np.zeros_like(F); s[k]=-F[k]/(b[k]-lp); s[oth]=-F[oth]/(b[oth]-ln)
    dx=V@s; nrm=np.linalg.norm(dx)
    if nrm>trust: dx*=trust/nrm
    return dx,V[:,k],b[k],int((b<0).sum()),k
checkpoint=a.tag+'.checkpoint.npz'
vprev=None; conv=False
if os.path.exists(checkpoint):
    z=np.load(checkpoint); X=z['X']; H=z['H']; e=float(z['e']); g=z['g']; vprev=z['vprev']
    if not vprev.size: vprev=None
    print('RESUME checkpoint',checkpoint,flush=True)
else: e,g=eg(X)
tr=open(a.tag+'_optim.xyz','a')
for it in range(a.maxsteps+1):
    gmax,grms=abs(g).max(),np.sqrt((g**2).mean())
    np.savez(checkpoint+'.new.npz',X=X,H=H,e=e,g=g,vprev=np.array([]) if vprev is None else vprev)
    os.replace(checkpoint+'.new.npz',checkpoint)
    dx,vprev,bk,nneg,k=step(H,g,vprev,a.trust)
    tr.write(f'{n}\nstep {it} E {e:.10f}\n'+''.join('%s %.8f %.8f %.8f\n'%(s,*(X[i]/B)) for i,s in enumerate(sym))); tr.flush()
    print('TSSTEP %3d E %.8f gmax %.2e grms %.2e followed-mode eig %.5f (index %d) n_neg %d |dx| %.4f'%(it,e,gmax,grms,bk,k,nneg,np.linalg.norm(dx)),flush=True)
    if gmax<4.5e-4 and grms<3.0e-4: conv=True; break
    if it==a.maxsteps: break
    Xn=X.copy(); Xn.reshape(-1)[ix]+=dx; e2,g2=eg(Xn)
    y=g2-g; r=y-H@dx; phi=(r@dx)**2/((r@r)*(dx@dx)+1e-30)   # Bofill: phi*SR1 + (1-phi)*Powell
    sr1=np.outer(r,r)/(r@dx+1e-30); pw=(np.outer(r,dx)+np.outer(dx,r))/(dx@dx)-(r@dx)*np.outer(dx,dx)/(dx@dx)**2
    H=H+phi*sr1+(1-phi)*pw; H=(H+H.T)/2; X,e,g=Xn,e2,g2
at2=[(s,X[i]/B) for i,s in enumerate(sym)]; m=dict(meta)
m.update(energy=e,xc=a.xc,basis='def2-svp',eps=4.0,converged=bool(conv),wall_s=round(time.time()-t0),ts_optimizer='runs3/run_ts_resume.py (qm/run_ts_cart.py plus checkpointing), P-RFO/Bofill',ts_final_gmax=float(gmax),ts_final_grms=float(grms),ts_steps=it)
save(a.tag+'.opt.xyz',at2,m,f'{a.tag} E={e:.8f} conv={conv}'); print(a.tag,'E',e,'conv',conv,flush=True)
