"""Partitioned-RFO transition-state optimiser in the Cartesian coordinates of the non-frozen atoms.
Needed because geomeTRIC's TS optimiser refuses frozen-atom constraints. Initial Hessian = active block of an analytic Hessian,
Bofill updates, mode following by overlap, trust radius on the step norm. Convergence: max|g|<4.5e-4, rms g<3.0e-4 Eh/bohr (active atoms)."""
import numpy as np
def prfo_step(g,H,vprev,trust):
    b,U=np.linalg.eigh((H+H.T)/2)
    k=0 if vprev is None else int(np.argmax(abs(U.T@vprev)))
    f=U.T@g; s=np.zeros_like(f)
    lp=b[k]/2+np.sqrt(b[k]**2/4+f[k]**2); s[k]=-f[k]/(b[k]-lp)          # maximise along the followed mode
    r=[i for i in range(len(b)) if i!=k]
    A=np.zeros((len(r)+1,len(r)+1)); A[:-1,:-1]=np.diag(b[r]); A[-1,:-1]=A[:-1,-1]=f[r]; ln=np.linalg.eigvalsh(A)[0]   # minimise along all others
    s[r]=-f[r]/(b[r]-ln)
    dx=U@s; n=np.linalg.norm(dx)
    if n>trust: dx*=trust/n
    return dx,U[:,k],b[k],k,(b<0).sum()
def bofill(H,dx,dg):
    xi=dg-H@dx; a=xi@dx; ms=np.outer(xi,xi)/a if abs(a)>1e-12 else 0*H
    powell=(np.outer(xi,dx)+np.outer(dx,xi))/(dx@dx)-a*np.outer(dx,dx)/(dx@dx)**2
    phi=a*a/((xi@xi)*(dx@dx)) if xi@xi>1e-20 else 1.0
    return H+phi*ms+(1-phi)*powell
def run(fun,x0,H0,maxsteps=80,trust=0.15,tmax=0.3,log=print,hessfun=None,rehess=0,v0=None):
    """fun(x)->(E,g); x in bohr (active coords, flat). Returns x,E,converged,history."""
    x=x0.copy(); H=H0.copy(); E,g=fun(x); v=v0; hist=[]
    for it in range(maxsteps):
        gm,gr=abs(g).max(),np.sqrt((g*g).mean())
        dx,v,bk,k,nneg=prfo_step(g,H,v,trust)
        log('PRFO %3d E %.8f gmax %.2e grms %.2e mode %d eig %.5f nneg %d trust %.3f |dx| %.3f'%(it,E,gm,gr,k,bk,nneg,trust,np.linalg.norm(dx))); hist.append((E,gm,gr))
        if gm<4.5e-4 and gr<3.0e-4: return x,E,True,hist
        if rehess and hessfun and it and it%rehess==0: H=hessfun(x); continue
        b=np.linalg.eigvalsh((H+H.T)/2)
        pred=g@dx+0.5*dx@H@dx; E2,g2=fun(x+dx); act=E2-E; q=act/pred if abs(pred)>1e-9 else 1.0
        if q<0.25 or q>4: trust=max(trust/2,0.02)
        elif 0.75<q<1.33 and np.linalg.norm(dx)>0.9*trust: trust=min(trust*1.5,tmax)
        H=bofill(H,dx,g2-g); x=x+dx; E,g=E2,g2
    return x,E,False,hist
if __name__=='__main__':   # self-test on the Muller-Brown surface
    A=[-200,-100,-170,15];a=[-1,-1,-6.5,.7];b=[0,0,11,.6];c=[-10,-10,-6.5,.7];X0=[1,0,-.5,-1];Y0=[0,.5,1.5,1]
    def f(p):
        x,y=p;E=0;g=np.zeros(2)
        for i in range(4):
            t=A[i]*np.exp(a[i]*(x-X0[i])**2+b[i]*(x-X0[i])*(y-Y0[i])+c[i]*(y-Y0[i])**2);E+=t
            g+=t*np.array([2*a[i]*(x-X0[i])+b[i]*(y-Y0[i]),b[i]*(x-X0[i])+2*c[i]*(y-Y0[i])])
        return E*1e-3,g*1e-3
    def nh(p,h=1e-4): return np.array([(f(p+h*e)[1]-f(p-h*e)[1])/(2*h) for e in np.eye(2)])
    p0=np.array([-0.75,0.55]); print(run(f,p0,nh(p0),trust=0.1)[:3])
