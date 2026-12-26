"""usage: lastframe.py TAG_optim.xyz OUT.xyz  (copies metadata from the HNE thiolate json)"""
import sys,json; sys.path.insert(0,'qm'); from common import *
meta=json.load(open('qm/WT_xtal_S_HNE_thiolate.json')); ls=open(sys.argv[1]).read().split('\n'); n=int(ls[0]); nf=(len(ls)-1)//(n+2); f=ls[(nf-1)*(n+2):]
at=[(l.split()[0],np.array(l.split()[1:4],float)) for l in f[2:2+n]]; save(sys.argv[2],at,meta,'last frame of '+sys.argv[1]+' '+f[1])
