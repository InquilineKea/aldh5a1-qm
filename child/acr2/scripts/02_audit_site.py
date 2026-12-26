import numpy as np
from Bio.PDB import PDBParser, Superimposer
P=PDBParser(QUIET=True)
q=P.get_structure('s','structures/2W8Q.pdb')[0]['A']
o=P.get_structure('o','structures/2W8O.pdb')[0]['A']
a=P.get_structure('a','structures/1O04.pdb')[0]['A']
nad={l.split()[2] if len(l[12:16].strip())<4 else l[12:16].strip():np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])]) for l in open('structures/NAD_from_1O04_in_2W8Q_frame.pdb')}
nad={l[12:16].strip():np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])]) for l in open('structures/NAD_from_1O04_in_2W8Q_frame.pdb')}
def sup(mob,ids_f,ids_m):
    s=Superimposer(); s.set_atoms([q[i][n] for i in ids_f for n in('N','CA','C')],[mob[i][n] for i in ids_m for n in('N','CA','C')]); return s
# 2W8O on 2W8Q, local around 340
loc=[i for i in range(300,345) if i in q and i in o]+[i for i in range(200,216)]
s=sup(o,loc,loc); R,T=s.rotran; print('2W8O local bb rmsd',round(s.rms,2))
sg=o[340]['SG'].coord@R+T
sin=[r for r in q if r.get_resname()=='SIN'][0]
print('2W8O Cys340 SG placed: d(SG..SSA C4)=%.2f d(SG..O3)=%.2f d(SG..C4N)=%.2f d(SG..E306 OE1/OE2 in 2W8Q)=%.2f/%.2f d(SG-CB_2W8Q A340)=%.2f'%tuple(np.linalg.norm(sg-x) for x in (sin['C4'].coord,sin['O3'].coord,nad['C4N'],q[306]['OE1'].coord,q[306]['OE2'].coord,q[340]['CB'].coord)))
for n in ('OE1','OE2'):
    print('2W8O E306',n,'vs nicotinamide min dist %.2f'%min(np.linalg.norm(o[306][n].coord@R+T-c) for k,c in nad.items() if k.endswith('N')))
# ALDH2 local
m={205:169,206:170,283:244,306:268,307:269,308:270,340:302,341:303,339:301}
s=Superimposer(); s.set_atoms([q[i][n] for i in m for n in('N','CA','C')],[a[m[i]][n] for i in m for n in('N','CA','C')]); R2,T2=s.rotran; print('ALDH2 active-site bb rmsd',round(s.rms,2))
for n in ('CB','CG','CD','OE1','OE2'):
    c=a[268][n].coord@R2+T2
    print('ALDH2 E268',n,c.round(2),'min d to NAD %.2f'%min(np.linalg.norm(c-x) for x in nad.values()), 'd to 2W8Q E306 same atom %.2f'%np.linalg.norm(c-q[306][n].coord))
og=a[302]['OG'].coord@R2+T2
print('ALDH2 S302 OG placed: d to SSA C4 %.2f, to C4N %.2f, to 2W8O-SG %.2f'%(np.linalg.norm(og-sin['C4'].coord),np.linalg.norm(og-nad['C4N']),np.linalg.norm(og-sg)))
# waters near site in 2W8Q
for r in q:
    if r.get_resname()=='HOH':
        d=min(np.linalg.norm(r['O'].coord-x.coord) for x in sin); d2=np.linalg.norm(r['O'].coord-q[306]['CD'].coord); d3=min(np.linalg.norm(r['O'].coord-x) for x in nad.values())
        if d<6 or d2<6: print('HOH',r.id[1],'dSSA %.2f dE306CD %.2f dNAD %.2f'%(d,d2,d3))
# K214, E515 geometry
print('K214 NZ - E515 OE1/2: %.2f %.2f ; E515 OE - E306 OE min %.2f'%(q[214]['NZ']-q[515]['OE1'],q[214]['NZ']-q[515]['OE2'],min(q[515][x]-q[306][y] for x in('OE1','OE2') for y in('OE1','OE2'))))
print('N205 ND2 - SSA O3 %.2f ; A340 N - O3 %.2f'%(np.linalg.norm(q[205]['ND2'].coord-sin['O3'].coord),np.linalg.norm(q[340]['N'].coord-sin['O3'].coord)))
