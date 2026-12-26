"""Move the Cys340 thiol proton to Glu306 OE2 (thiolate/Glu-COOH state). usage: make_thiolate.py IN.xyz OUT.xyz"""
import sys; sys.path.insert(0,'qm'); from common import *
at,meta=load(sys.argv[1]); L=meta['labels']; h=L.index('CYS340:SG-H'); oe=L.index('GLU306:OE2'); cd=L.index('GLU306:CD')
v=at[oe][1]-at[cd][1]; at[h]=('H',at[oe][1]+v/np.linalg.norm(v)*0.98); L[h]='GLU306:OE2-H'; meta['state']='thiolate/GluH'
save(sys.argv[2],at,meta,'thiolate/GluH start'); print({l:i for i,l in enumerate(L) if l.split(':')[0] in('HNE','ACR') or l in('CYS340:SG','NAD:C4N','GLU306:OE2-H','CYS340:N-H')})
