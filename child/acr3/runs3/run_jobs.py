"""Finite sequential phase-3 runner. JSON jobs have argv/log; stops on process errors or cap.
Run from bundle root. Completed entries never rerun; external modifications require a new job ID.
"""
import subprocess,json,time,os,sys
from pathlib import Path
jobs=json.load(open(sys.argv[1])); statepath=Path('runs3/job_state.json')
state=json.load(open(statepath)) if statepath.exists() else {}
env=os.environ.copy();env['PYTHONDONTWRITEBYTECODE']='1';env['OMP_NUM_THREADS']='4'
env['LD_LIBRARY_PATH']=str(Path('env/lib/python3.10/site-packages/cutensor/lib').resolve())+':'+env.get('LD_LIBRARY_PATH','')
for job in jobs:
 if state.get(job['id'],{}).get('rc')==0:continue
 used=sum(v.get('seconds',0) for v in state.values())+3600*2.0
 if used>19.8*3600:
  print('BUDGET STOP',used/3600,flush=True);break
 t=time.time();print(time.strftime('%FT%TZ',time.gmtime()),'START',job['id'],flush=True)
 with open(job['log'],'a') as log:
  rc=subprocess.run(job['argv'],stdout=log,stderr=subprocess.STDOUT,env=env).returncode
 state[job['id']]={'rc':rc,'seconds':time.time()-t,'argv':job['argv'],'finished_utc':time.strftime('%FT%TZ',time.gmtime())}
 statepath.write_text(json.dumps(state,indent=2));print('END',job['id'],state[job['id']]['seconds'],'rc',rc,flush=True)
 if rc:break
