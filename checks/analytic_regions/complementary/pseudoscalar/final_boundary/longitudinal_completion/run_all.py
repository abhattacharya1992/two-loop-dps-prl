#!/usr/bin/env python3
from pathlib import Path
import subprocess,sys,time,json
root=Path(__file__).resolve().parent
(root/'results').mkdir(parents=True,exist_ok=True)
(root/'logs').mkdir(parents=True,exist_ok=True)
steps=[]
for name in ('complete_longitudinal.py',):
 print('RUN',name,flush=True);start=time.time()
 p=subprocess.run([sys.executable,str(root/'source'/name)],cwd=root,text=True,capture_output=True)
 (root/'logs'/name.replace('.py','.log')).write_text(p.stdout+p.stderr)
 print(p.stdout,end='',flush=True)
 if p.stderr:print(p.stderr,end='',file=sys.stderr,flush=True)
 steps.append({'script':name,'exit_code':p.returncode,'elapsed_seconds':time.time()-start})
 (root/'results/run_status.json').write_text(json.dumps({'status':'PASS' if p.returncode==0 else 'FAIL','steps':steps},indent=2)+'\n')
 if p.returncode:raise SystemExit(p.returncode)
print('PASS source-only longitudinal-completion runner',flush=True)
