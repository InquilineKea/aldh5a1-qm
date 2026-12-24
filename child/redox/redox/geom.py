"""usage: geom.py TAG...  -> S-S, CA-CA, chi angles, C-S bonds, energy and frequency summary of redox/TAG.opt.xyz"""
import sys,numpy as np; sys.path.insert(0,'qm'); from common import load
def dih(a,b,c,d):
    b1,b2,b3=b-a,c-b,d-c; n1,n2=np.cross(b1,b2),np.cross(b2,b3); return np.degrees(np.arctan2(np.dot(np.cross(n1,n2),b2/np.linalg.norm(b2)),np.dot(n1,n2)))
for t in sys.argv[1:]:
    at,m=load(f'redox/{t}.opt.xyz'); L=m['labels']; X=lambda n: at[L.index(n)][1]; D=lambda a,b: np.linalg.norm(X(a)-X(b))
    c=lambda r: dih(X(f'CYS{r}:N'),X(f'CYS{r}:CA'),X(f'CYS{r}:CB'),X(f'CYS{r}:SG'))
    print('%-18s q %2d SS %5.2f CACA %5.2f CBCB %5.2f chi1 %7.1f %7.1f CS %.2f %.2f CSSC %7.1f E %.6f conv %s nimag %s low %s ZPE %s G %s'%(t,m['charge'],D('CYS340:SG','CYS342:SG'),D('CYS340:CA','CYS342:CA'),D('CYS340:CB','CYS342:CB'),c(340),c(342),D('CYS340:CB','CYS340:SG'),D('CYS342:CB','CYS342:SG'),dih(X('CYS340:CB'),X('CYS340:SG'),X('CYS342:SG'),X('CYS342:CB')),m['energy'],m.get('converged'),m.get('n_imag'),np.round(m.get('lowest',[0])[:2],0),m.get('zpe') and round(m['zpe'],5),m.get('gcorr_vib') and round(m['gcorr_vib'],5)))
