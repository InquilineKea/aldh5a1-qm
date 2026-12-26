"""Generic staged xTB walker (starting-guess generator only). xTB is not used for chemistry.
usage: xtb_walk.py IN.xyz OUTTAG WALKFILE
WALKFILE lines: whitespace-separated flat triples 'i j d [i j d ...]' (0-based indices) per stage.
SG...NAD:C4N is always held at 3.7 A. HNE:C9 is released from the frozen list."""
import sys,json; sys.path.insert(0,'qm'); from common import *; import xtbtools
xtbtools.XTB=os.path.abspath('tools/xtb-dist/bin/xtb')
meta=json.load(open('qm/WT_xtal_S_HNE_thiolate.json')); L=meta['labels']
frozen=[i for i in meta['frozen'] if L[i]!='HNE:C9']
inp,tag,sf=sys.argv[1],sys.argv[2],sys.argv[3]
at,m=load(inp)
stages=[]
for l in open(sf):
    v=l.split()
    if v: stages.append([(int(v[k]),int(v[k+1]),float(v[k+2])) for k in range(0,len(v),3)])
ok=0
for k,cons in enumerate(stages):
    cons=cons+[(11,42,3.7)]
    try:
        at,e=xtbtools.xtb(at,meta['charge'],frozen,f'{tag}.stage{k}',cons=cons,fc=1.0)
        print('stage',k,'ok','E',e,flush=True); ok=k
    except Exception as ex:
        print('stage',k,'FAILED',ex,flush=True); break
meta2=dict(meta); meta2['frozen']=frozen
save(tag+'.xyz',at,meta2,'xtb walked starting guess (C9 released), last ok stage %d'%ok)
print('written',tag+'.xyz','last ok stage',ok,flush=True)
