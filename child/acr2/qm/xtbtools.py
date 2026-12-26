import subprocess, os, numpy as np, shutil, json, tempfile
XTB=os.path.abspath(os.environ.get('XTB','tools/xtb-dist/bin/xtb'))
def xtb(at,charge,frozen,tag,cons=(),fc=2.0,fixmode='fix',opt=True,level='normal',solv='ether',hess=False,nproc=4):
    d=os.path.abspath(tag+'.xtb'); os.makedirs(d,exist_ok=True)
    with open(d+'/in.xyz','w') as f:
        f.write(f'{len(at)}\n\n'); [f.write('%-2s %14.8f %14.8f %14.8f\n'%(s,*x)) for s,x in at]
    with open(d+'/xc.inp','w') as f:
        # fixmode='constrain': hold the frozen set by harmonic restraints on its internal distances ($constrain atoms:) --
        # xtb 6.7.1 $fix combined with strong distance restraints tore the caps off / broke the SCC here
        if frozen and fixmode=='fix': f.write('$fix\n atoms: '+','.join(str(i+1) for i in frozen)+'\n')
        if cons or fixmode!='fix':
            f.write(f'$constrain\n force constant={fc}\n')
            if frozen and fixmode!='fix': f.write(' atoms: '+','.join(str(i+1) for i in frozen)+'\n')
            for i,j,r in cons: f.write(f' distance: {i+1}, {j+1}, {r:.4f}\n')
        f.write('$end\n')
    cmd=[XTB,'in.xyz','--chrg',str(charge),'--alpb',solv,'--input','xc.inp','-P',str(nproc)]
    if opt: cmd+=['--opt',level]
    if hess: cmd+=['--hess']
    env=dict(os.environ,OMP_NUM_THREADS=str(nproc),OMP_STACKSIZE='2G')
    r=subprocess.run(cmd,cwd=d,capture_output=True,text=True,env=env); open(d+'/xtb.out','w').write(r.stdout+r.stderr)
    e=[float(l.split()[3]) for l in r.stdout.split('\n') if 'TOTAL ENERGY' in l]
    if not e: raise RuntimeError('xtb failed '+d)
    if opt:
        L=open(d+'/xtbopt.xyz').read().split('\n'); at=[(l.split()[0],np.array(l.split()[1:4],float)) for l in L[2:2+len(at)]]
    return at,e[-1]
def dist(at,i,j): return float(np.linalg.norm(at[i][1]-at[j][1]))
def scan(at,charge,frozen,tag,i,j,values,extra=()):
    out=[]
    for k,r in enumerate(values):
        at,e=xtb(at,charge,frozen,f'{tag}_{k:02d}',cons=[(i,j,r)]+list(extra)); out.append((r,e,at)); print('%s %5.2f %12.6f %7.2f'%(tag,r,e,(e-out[0][1])*627.509),flush=True)
    return out
