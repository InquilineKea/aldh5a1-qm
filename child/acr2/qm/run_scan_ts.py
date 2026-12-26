"""Relaxed scan along one distance -> highest interior point -> Hessian -> TS optimisation -> frequencies -> +/- mode relaxations.
Every step runs in its own process (qm/run_opt.py, qm/run_freq.py) so Hessians start with a clean GPU memory pool,
and the whole procedure is resumable: finished steps (existing *.opt.xyz / frequencies) are skipped.
usage: run_scan_ts.py IN.xyz TAG i j v1,v2,... [--keep i j d]... [--noirc] [--xc XC]   (0-based atom indices)"""
import sys,argparse,subprocess; sys.path.insert(0,'qm'); from common import *
ap=argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('tag'); ap.add_argument('i',type=int); ap.add_argument('j',type=int); ap.add_argument('vals')
ap.add_argument('--keep',nargs=3,action='append',default=[]); ap.add_argument('--noirc',action='store_true'); ap.add_argument('--xc',default='b3lyp-d3bj')
a=ap.parse_args(); PY=sys.executable
def run(args,log):
    with open(log,'a') as f: r=subprocess.run([PY]+args,stdout=f,stderr=subprocess.STDOUT)
    return r.returncode
d=lambda fn: float(np.linalg.norm(load(fn)[0][a.i][1]-load(fn)[0][a.j][1]))
keep=sum([['--keep' if False else '--set',i,j,v] for i,j,v in a.keep],[])
res=[]; prev=a.inp
for k,v in enumerate(float(x) for x in a.vals.split(',')):
    t=f'{a.tag}.scan{k:02d}'
    if not os.path.exists(t+'.opt.xyz'):
        run(['qm/run_opt.py',prev,t,'--set',str(a.i),str(a.j),'%.4f'%v,'--maxsteps','60','--xc',a.xc]+keep,t+'.out')
    at,m=load(t+'.opt.xyz'); res.append((v,m['energy'],t+'.opt.xyz',m['converged'])); prev=t+'.opt.xyz'
    print('SCAN %s %.3f %.8f %7.2f conv %s'%(a.tag,v,m['energy'],(m['energy']-res[0][1])*627.509,m['converged']),flush=True)
E=[r[1] for r in res]; k=int(np.argmax(E))
if k in (0,len(E)-1): print('NO INTERIOR MAXIMUM along scan; stopping',flush=True); sys.exit()
guess=res[k][2]; gtag=guess.replace('.opt.xyz','')
run(['qm/run_freq.py',guess,'--xc',a.xc],gtag+'.freq.out'); print('guess Hessian lowest',load(guess)[1].get('lowest'),flush=True)
ts=a.tag+'.TS'
if not os.path.exists(ts+'.opt.xyz'):
    run(['qm/run_ts_cart.py',guess,ts,'--hess',gtag+'.hessian.npy','--maxsteps','60','--xc',a.xc],ts+'.out')  # geomeTRIC TS search refuses frozen atoms
run(['qm/run_freq.py',ts+'.opt.xyz','--xc',a.xc],ts+'.freq.out')
at2,m=load(ts+'.opt.xyz'); m['scan_coord_at_TS']=d(ts+'.opt.xyz'); save(ts+'.opt.xyz',at2,m,f"{a.tag} TS E={m['energy']:.8f} nimag={m['n_imag']} imag={m['lowest'][0]:.1f}")
print('TS %s E %.8f conv %s nimag %d lowest %s coord %.3f'%(a.tag,m['energy'],m['converged'],m['n_imag'],np.round(m['lowest'],1),m['scan_coord_at_TS']),flush=True)
if a.noirc: sys.exit()
disp=np.array(m['lowest_mode'])
for sgn,nm in ((1,'fwd'),(-1,'rev')):
    t=f'{a.tag}.{nm}'
    if not os.path.exists(t+'.opt.xyz'):
        g=[(s,x+sgn*0.25*disp[i]) for i,(s,x) in enumerate(at2)]; mm=dict(m)
        for kk in ('energy','freqs_cm1','imag_mode','lowest_mode','n_imag','lowest','zpe','gcorr_vib','converged'): mm.pop(kk,None)
        save(t+'.start.xyz',g,mm,f'{a.tag} TS displaced {nm}')
        run(['qm/run_opt.py',t+'.start.xyz',t,'--maxsteps','150','--xc',a.xc],t+'.out')
    run(['qm/run_freq.py',t+'.opt.xyz','--xc',a.xc],t+'.freq.out'); g2,mm=load(t+'.opt.xyz')
    print('END %s %s E %.8f coord %.3f dE(TS-end) %.2f nimag %d conv %s'%(a.tag,nm,mm['energy'],d(t+'.opt.xyz'),(m['energy']-mm['energy'])*627.509,mm['n_imag'],mm['converged']),flush=True)
