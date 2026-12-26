import sys, mdtraj as md, numpy as np
t=md.load(sys.argv[1]); top=t.topology
def at(sel): 
    i=top.select(sel); assert len(i)>=1,sel; return i
for ch in (0,1):
    nad=[r for r in top.residues if r.name=='NAD'][ch]; ssa=[r for r in top.residues if r.name=='SSA'][ch]
    def L(res,n): return [a.index for a in res.atoms if a.name==n][0]
    # ligand atom names from openff: element+index; identify by chemistry
    xyz=t.xyz[0]*10
    sg=at(f'chainid {ch} and resSeq 340 and name SG')[0]
    oe=at(f'chainid {ch} and resSeq 306 and name OE1 OE2')
    nd2=at(f'chainid {ch} and resSeq 205 and name ND2')[0]; n340=at(f'chainid {ch} and resSeq 340 and name N')[0]
    hs=[a for a in ssa.atoms if a.element.symbol!='H']; cal=hs[5]; oal=hs[6]
    heavy=[a for a in nad.atoms if a.element.symbol!='H']; c4n=heavy[41]; 
    d=lambda i,j: np.linalg.norm(xyz[i]-xyz[j])
    print(f'chain {ch}: SG-C(ald) {d(sg,cal.index):.2f}  C(ald)-C4N {d(cal.index,c4n.index):.2f}  SG-C4N {d(sg,c4n.index):.2f}  SG-OE(306) {min(d(sg,i) for i in oe):.2f}  O(ald)-N205ND2 {d(oal.index,nd2):.2f}  O(ald)-N340 {d(oal.index,n340):.2f}')
    lig=[a.index for a in nad.atoms if a.element.symbol!="H"]; pr=top.select(f'protein and not element H')
    dm=np.linalg.norm(xyz[lig][:,None]-xyz[pr][None],axis=2); print('   min NAD-protein heavy contact %.2f'%dm.min())
