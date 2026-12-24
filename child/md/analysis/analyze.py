"""Per-frame active-site geometry / accessibility analysis of the solute-only trajectories.
usage: analyze.py VARIANT SEED [DCD]   -> analysis/out/VARIANT_sSEED_site{A,B}.csv, VARIANT_sSEED_global.csv,
                                           VARIANT_sSEED_rmsf.csv, VARIANT_sSEED_contacts.csv
Site A = chain A catalytic residues + first NAD/SSA copy; partner subunit = chain B.  Site B = the reverse.
Frame i (0-based) is at production time (i+1)*10 ps.  Distances in Angstrom, angles in degrees, SASA in A^2."""
import sys, numpy as np, mdtraj as md, pandas as pd, itertools, os
var,seed=sys.argv[1],int(sys.argv[2]); d=f'md/{var}'
dcd=sys.argv[3] if len(sys.argv)>3 else f'{d}/prod_s{seed}.dcd'
os.makedirs('analysis/out',exist_ok=True)
ref=md.load(f'{d}/solute.pdb'); top=ref.topology
t=md.load(dcd,top=top); ch=list(top.chains); nf=t.n_frames
# The reporter wraps each molecule into the periodic box independently (cubic box). Re-image so the complex is whole:
# chain B -> nearest image to chain A; each ligand -> nearest image to the Cys340 SG of its own site.
L=t.unitcell_lengths.copy(); xyz=t.xyz.copy(); nshift=0
def reimage(atoms,anchor):
    global nshift
    dlt=xyz[:,atoms].mean(1)-anchor; sh=np.round(dlt/L)*L; nshift+=int((np.abs(sh)>0).any(1).sum()); xyz[:,atoms]-=sh[:,None,:]
ai=lambda *cs:[a.index for c in cs for a in ch[c].atoms]
reimage(ai(1),xyz[:,ai(0)].mean(1))
for c,ligs in ((0,(2,3)),(0,(6,7)),(1,(4,5)),(1,(8,9))):
    reimage(ai(*ligs),xyz[:,top.select(f'chainid {c} and resSeq 340 and name SG')[0]])
print('re-imaged molecule-frames:',nshift)
t.xyz=xyz; t.unitcell_lengths=None; t.unitcell_angles=None
X=t.xyz*10; X0=ref.xyz[0]*10
NADN="PA O1A O2A O5B C5B C4B O4B C3B O3B C2B O2B C1B N9A C8A N7A C5A C6A N6A N1A C2A N3A C4A O3 PN O1N O2N O5D C5D C4D O4D C3D O3D C2D O2D C1D N1N C2N C3N C7N O7N N7N C4N C5N C6N".split()
SSAN="C1 O1 O2 C2 C3 C4 O3".split(); NIC="N1N C2N C3N C7N O7N N7N C4N C5N C6N".split()
def P(c,r,n): return top.select(f'chainid {c} and resSeq {r} and name {n}')[0]
def dist(i,j): return np.linalg.norm(X[:,i]-X[:,j],axis=1)
def mind(I,J): return np.min(np.linalg.norm(X[:,I][:,:,None,:]-X[:,J][:,None,:,:],axis=-1),axis=(1,2))
def ang(i,j,k):
    a=X[:,i]-X[:,j]; b=X[:,k]-X[:,j]
    return np.degrees(np.arccos(np.clip((a*b).sum(1)/np.linalg.norm(a,axis=1)/np.linalg.norm(b,axis=1),-1,1)))
def fit_rmsd(fit,sel):
    """superpose every frame on the reference using atoms `fit`; return RMSD of atoms `sel` (no further fitting)"""
    out=np.empty(nf); A0=X0[fit]; c0=A0.mean(0)
    for f in range(nf):
        A=X[f,fit]; c=A.mean(0); H=(A-c).T@(A0-c0); U,S,Vt=np.linalg.svd(H); D=np.diag([1,1,np.sign(np.linalg.det(U@Vt))]); R=U@D@Vt
        out[f]=np.sqrt((((X[f,sel]-c)@R+c0-X0[sel])**2).sum(1).mean())
    return out
heavy=lambda c,r: [a.index for a in top.atoms if a.residue.chain.index==c and a.residue.resSeq==r and a.element.symbol!='H']
side=lambda c,r: [a.index for a in top.atoms if a.residue.chain.index==c and a.residue.resSeq==r and a.element.symbol!='H' and a.name not in('N','CA','C','O')]
print('SASA...',flush=True)
sasa=md.shrake_rupley(t,probe_radius=0.14,n_sphere_points=240,mode='atom')*100
sites={'A':(0,1,2,3,6,7),'B':(1,0,4,5,8,9)}
for s,(c,pc,cn,cnh,cs,csh) in sites.items():
    nad=dict(zip(NADN,[a.index for a in ch[cn].atoms])); ssa=dict(zip(SSAN,[a.index for a in ch[cs].atoms]))
    ssaH=[a.index for a in ch[csh].atoms]
    Hald=ssaH[int(np.argmin(np.linalg.norm(X0[ssaH]-X0[ssa['C4']],axis=1)))]; assert np.linalg.norm(X0[Hald]-X0[ssa['C4']])<1.25
    SG=P(c,340,'SG'); SG2=P(c,342,'SG'); OE=[P(c,306,'OE1'),P(c,306,'OE2')]
    C4,O3,C4N=ssa['C4'],ssa['O3'],nad['C4N']; carb=[ssa['O1'],ssa['O2']]
    gua=lambda r:[P(c,r,n) for n in('NE','NH1','NH2')]
    o={'time_ns':(np.arange(nf)+1)*0.01}
    o['d_SG_Cald']=dist(SG,C4); o['d_Cald_C4N']=dist(C4,C4N); o['d_Hald_C4N']=dist(Hald,C4N); o['d_SG_C4N']=dist(SG,C4N)
    o['ang_SG_Cald_O']=ang(SG,C4,O3); o['ang_Cald_Hald_C4N']=ang(C4,Hald,C4N)
    o['NAC_S']=((o['d_SG_Cald']<=3.6)&(o['ang_SG_Cald_O']>=85)&(o['ang_SG_Cald_O']<=125)).astype(int)
    o['NAC_H']=((o['d_Hald_C4N']<=3.0)&(o['ang_Cald_Hald_C4N']>=120)).astype(int)
    o['NAC_both']=o['NAC_S']*o['NAC_H']
    o['d_SG_Glu306O']=np.minimum(dist(SG,OE[0]),dist(SG,OE[1]))
    o['d_Oald_Cys340N']=dist(O3,P(c,340,'N')); o['d_Oald_Asn205ND2']=dist(O3,P(c,205,'ND2'))
    o['oxyanion_hole']=((o['d_Oald_Cys340N']<=3.5)|(o['d_Oald_Asn205ND2']<=3.5)).astype(int)
    o['d_COO_Arg213']=mind(carb,gua(213)); o['d_COO_Arg334']=mind(carb,gua(334)); o['d_COO_Ser498OG']=mind(carb,[P(c,498,'OG')])
    o['d_SG340_SG342']=dist(SG,SG2)
    q=[P(c,340,n) for n in('N','CA','CB')]+[SG]; b1,b2,b3=X[:,q[1]]-X[:,q[0]],X[:,q[2]]-X[:,q[1]],X[:,q[3]]-X[:,q[2]]
    n1,n2=np.cross(b1,b2),np.cross(b2,b3); chi=np.degrees(np.arctan2((np.cross(n1,n2)*b2/np.linalg.norm(b2,axis=1)[:,None]).sum(1),(n1*n2).sum(1)))
    o['Cys340_chi1']=chi; o['Cys340_chi1_gminus']=((chi>-120)&(chi<0)).astype(int); o['Cys340_chi1_gplus']=((chi>0)&(chi<120)).astype(int)   # remainder = trans
    site_bb=[a.index for a in top.atoms if a.residue.chain.index==c and a.name in('N','CA','C') and np.linalg.norm(X0[top.select(f'chainid {c} and resSeq {a.residue.resSeq} and name CA')[0]]-X0[SG])<12.0]
    o['rmsd_nicotinamide']=fit_rmsd(site_bb,[nad[n] for n in NIC]); o['rmsd_NAD_heavy']=fit_rmsd(site_bb,list(nad.values()))
    o['rmsd_SSA']=fit_rmsd(site_bb,list(ssa.values())); o['rmsd_site_bb']=fit_rmsd(site_bb,site_bb)
    o['sasa_SG340']=sasa[:,SG]; o['sasa_SSA']=sasa[:,list(ssa.values())+ssaH].sum(1)
    reg=[i for r in (498,499,500,501) for i in heavy(c,r)]
    o["d_p180_498to501"]=mind(heavy(pc,180),reg); o["d_p182_498to501"]=mind(heavy(pc,182),reg)
    o["dCA_p180_501"]=dist(P(pc,180,'CA'),P(c,501,'CA')); o["dCA_p182_501"]=dist(P(pc,182,'CA'),P(c,501,'CA'))
    o["d_p180sc_SSAcoo"]=mind(side(pc,180),carb); o["d_p180_SG340"]=mind(heavy(pc,180),[SG])
    pd.DataFrame(o).to_csv(f'analysis/out/{var}_s{seed}_site{s}.csv',index=False,float_format='%.3f')
# global: backbone RMSD (per-chain fit), regional RMSD after chain fit, interface contacts
g={'time_ns':(np.arange(nf)+1)*0.01}; rm=[]
for c,cl in ((0,'A'),(1,'B')):
    bb=top.select(f'chainid {c} and backbone'); ca=top.select(f'chainid {c} and name CA'); pc=1-c
    g[f'rmsd_bb_{cl}']=fit_rmsd(bb,bb)
    for nm,(a,b) in {'170_190':(170,190),'335_345':(335,345)}.items():
        g[f'rmsd_bb_{nm}_{cl}']=fit_rmsd(bb,top.select(f'chainid {c} and backbone and resSeq {a} to {b}'))
    other=np.array([a.index for a in ch[pc].atoms if a.element.symbol!='H'])
    for r in (180,182):
        h=heavy(c,r); D=np.linalg.norm(X[:,h][:,:,None,:]-X[:,other][:,None,:,:],axis=-1)
        g[f'ncont_{r}{cl}_partner']=(D<4.5).sum(axis=(1,2))
        resid=np.array([top.atom(i).residue.resSeq for i in other]); k=200   # occupancy over frames at t >= 2 ns
        m=(D[k-1:].min(axis=1)<4.5)
        for rr in np.unique(resid):
            occ=m[:,resid==rr].any(1).mean() if m.shape[0] else np.nan
            if occ>0.05: rm.append((var,seed,f'{r}{cl}',f'{top.atom(other[resid==rr][0]).residue.name}{rr}{"BA"[c]}',round(float(occ),3)))
alldimer=top.select('(chainid 0 or chainid 1) and backbone'); g['rmsd_bb_dimer']=fit_rmsd(alldimer,alldimer)
pd.DataFrame(g).to_csv(f'analysis/out/{var}_s{seed}_global.csv',index=False,float_format='%.3f')
pd.DataFrame(rm,columns='variant seed residue partner_residue occupancy_after_2ns'.split()).to_csv(f'analysis/out/{var}_s{seed}_contacts.csv',index=False)
# CA RMSF per chain over frames >= 2 ns (fit on chain backbone to the average structure via reference fit)
k=199; rows=[]
if nf>k+10:
    for c,cl in ((0,'A'),(1,'B')):
        sub=t[k:].atom_slice(top.select(f'chainid {c}')); st=sub.topology; bb=st.select('backbone'); ca=st.select('name CA')
        sub.superpose(sub,0,atom_indices=bb); avg=sub.xyz.mean(0); 
        for it in range(2):
            tmp=md.Trajectory(avg[None],st); sub.superpose(tmp,0,atom_indices=bb); avg=sub.xyz.mean(0)
        f=np.sqrt(((sub.xyz[:,ca]-avg[ca])**2).sum(-1).mean(0))*10
        rows+= [(cl,st.atom(i).residue.resSeq,st.atom(i).residue.name,round(float(x),3)) for i,x in zip(ca,f)]
    pd.DataFrame(rows,columns='chain resSeq resname rmsf_CA'.split()).to_csv(f'analysis/out/{var}_s{seed}_rmsf.csv',index=False)
print('done',var,seed,nf,'frames')
