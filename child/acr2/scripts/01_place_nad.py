"""Transplant NAD+ (hydride-transfer conformation, human ALDH2 C302S, PDB 1O04) into human SSADH
(2W8Q, C340A+SSA) by local CA superposition; validate against the experimental ADP moiety of 2W8R."""
import numpy as np, sys
from Bio.PDB import PDBParser, Superimposer, PPBuilder, PDBIO, Select
from Bio.Align import PairwiseAligner, substitution_matrices
P=PDBParser(QUIET=True)
ss=P.get_structure('s','structures/2W8Q.pdb')[0]['A']
nadr=P.get_structure('r','structures/2W8R.pdb')[0]['A']
src=sys.argv[1] if len(sys.argv)>1 else '1O04'
al=P.get_structure('a',f'structures/{src}.pdb')[0]['A']
from Bio.SeqUtils import seq1
def seqres(ch):
    rs=[r for r in ch if r.id[0]==' ' and 'CA' in r]
    return rs, ''.join(seq1(r.get_resname()) for r in rs)
r1,s1=seqres(ss); r2,s2=seqres(al)
A=PairwiseAligner(); A.substitution_matrix=substitution_matrices.load('BLOSUM62'); A.open_gap_score=-11; A.extend_gap_score=-1
aln=A.align(s1,s2)[0]
pairs=[]
for (a0,a1),(b0,b1) in zip(*aln.aligned):
    for i,j in zip(range(a0,a1),range(b0,b1)): pairs.append((r1[i],r2[j]))
ident=sum(seq1(a.get_resname())==seq1(b.get_resname()) for a,b in pairs)/len(pairs)
m={a.id[1]:b.id[1] for a,b in pairs}
print('aligned',len(pairs),'identity %.2f'%ident)
print('SSADH->ALDH2 map:',{k:(m.get(k), al[m[k]].get_resname() if k in m else None) for k in (205,213,214,306,340,342,334,498,515,228,231,285,288)})
nad=[r for r in al if r.get_resname() in('NAD','NAI')][0]
sup=Superimposer()
def fit(sel):
    fa=[a['CA'] for a,b in sel]; mv=[b['CA'] for a,b in sel]
    sup.set_atoms(fa,mv); return sup.rms
print('global CA rmsd',round(fit(pairs),2),len(pairs))
# iterative local fit: residues within 12 A of NAD in ALDH2
nc=np.array([a.coord for a in nad])
loc=[(a,b) for a,b in pairs if np.min(np.linalg.norm(nc-b['CA'].coord,axis=1))<10]
for it in range(3):
    rms=fit(loc); rot,tran=sup.rotran
    d=[np.linalg.norm(a['CA'].coord-(b['CA'].coord@rot+tran)) for a,b in loc]
    loc=[p for p,x in zip(loc,d) if x<2.0]
print('local CA rmsd',round(fit(loc),2),len(loc))
rot,tran=sup.rotran
newc={a.get_id():a.coord@rot+tran for a in nad}
adp=[r for r in nadr if r.get_resname()=='ADP'][0]
# 2W8R and 2W8Q are isomorphous (same cell); compare directly after superposing 2W8R on 2W8Q
s2=Superimposer(); common=[(ss[r.id]['CA'],r['CA']) for r in nadr if r.id[0]==' ' and r.id in ss and 'CA' in r and 'CA' in ss[r.id]]
s2.set_atoms([c[0] for c in common],[c[1] for c in common]); print('2W8R on 2W8Q CA rmsd',round(s2.rms,2))
R2,T2=s2.rotran
namemap={"PA":"PA","O1A":"O1A","O2A":"O2A","O5'":"O5B","C5'":"C5B","C4'":"C4B","O4'":"O4B","C3'":"C3B","O3'":"O3B","C2'":"C2B","O2'":"O2B","C1'":"C1B","N9":"N9A","C8":"C8A","N7":"N7A","C5":"C5A","C6":"C6A","N6":"N6A","N1":"N1A","C2":"C2A","N3":"N3A","C4":"C4A","PB":"PN","O3A":"O3"}
dd=[]
for a in adp:
    k=namemap.get(a.get_id())
    if k and k in newc:
        d=np.linalg.norm(a.coord@R2+T2-newc[k]); dd.append((a.get_id(),round(float(d),2)))
print('ADP(2W8R exp) vs transplanted NAD adenosine-diphosphate deviations:',dd)
print('RMSD %.2f'%np.sqrt(np.mean([x[1]**2 for x in dd])))
sin=[r for r in ss if r.get_resname()=='SIN'][0]
c4n=newc['C4N']
print('C4N...SSA C4 (aldehyde C)',round(float(np.linalg.norm(c4n-sin['C4'].coord)),2),' C4N...A340 CB',round(float(np.linalg.norm(c4n-ss[340]['CB'].coord)),2))
# clashes
mind=[]
for r in ss:
    for a in r:
        for k,c in newc.items():
            d=np.linalg.norm(a.coord-c)
            if d<2.6: mind.append((r.get_resname(),r.id[1],a.get_id(),k,round(float(d),2)))
print('contacts <2.6 A:',mind)
with open(f'structures/NAD_from_{src}_in_2W8Q_frame.pdb','w') as f:
    for i,a in enumerate(nad):
        x,y,z=newc[a.get_id()]
        f.write("HETATM%5d %-4s NAD A 600    %8.3f%8.3f%8.3f  1.00%6.2f          %2s\n"%(i+1,a.get_id() if len(a.get_id())==4 else ' '+a.get_id(),x,y,z,a.bfactor,a.element))
