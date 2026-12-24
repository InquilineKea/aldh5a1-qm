"""Staged xTB reactive-pose builder (starting-guess generator only).
usage: xtb_stage.py IN.xyz OUTTAG STAGESFILE --extra i j d [--extra ...]
STAGESFILE lines: sc hc oc  (S-C1, H-C4N, O-ND2 targets)"""
import sys,json; sys.path.insert(0,'qm'); from common import *; import xtbtools
xtbtools.XTB=os.path.abspath('tools/xtb-dist/bin/xtb')
meta=json.load(open('qm/WT_xtal_S_HNE_thiolate.json')); L=meta['labels']
frozen=[i for i in meta['frozen'] if L[i]!='HNE:C9']  # release HNE tail anchor
inp,tag,sf=sys.argv[1],sys.argv[2],sys.argv[3]
extra=[]
if '--extra' in sys.argv:
    k=sys.argv.index('--extra')
    # collect triples after each --extra occurrence
    args=sys.argv[4:]
    extra=[(int(args[i+1]),int(args[i+2]),float(args[i+3])) for i,a in enumerate(args) if a=='--extra']
at,m=load(inp) if inp.endswith('.opt.xyz') or inp.endswith('.xyz') and os.path.exists(inp.replace('.xyz','.json')) else (None,None)
if at is None:
    ls=open(inp).read().split('\n'); n=int(ls[0])
    at=[(l.split()[0],np.array(l.split()[1:4],float)) for l in ls[2:2+n]]
stages=[tuple(float(x) for x in l.split()) for l in open(sf) if l.strip()]
for k,(sc,hc,oc) in enumerate(stages):
    cons=[(11,49,sc),(59,42,hc),(48,26,oc),(11,42,3.7)]+extra
    at,e=xtbtools.xtb(at,meta['charge'],frozen,f'{tag}.stage{k}',cons=cons,fc=1.0)
    print('stage',k,'sc hc oc',sc,hc,oc,'E',e,flush=True)
meta2=dict(meta); meta2['frozen']=frozen
save(tag+'.xyz',at,meta2,'xtb staged reactive pose (C9 released)')
print('written',tag+'.xyz',flush=True)
