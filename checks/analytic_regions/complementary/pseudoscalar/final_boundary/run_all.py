#!/usr/bin/env python3
"""Reproduce the new boundary from a directory containing source files only."""
from pathlib import Path
import subprocess,sys,json,time
root=Path(__file__).resolve().parent
(root/'results').mkdir(parents=True,exist_ok=True)
(root/'logs').mkdir(parents=True,exist_ok=True)
record=[]
for name in ('longitudinal_boundary_tensor.py','analyze_boundary.py','sign_chambers_and_U.py'):
 print('RUN',name,flush=True);start=time.time()
 p=subprocess.run([sys.executable,str(root/'source'/name)],cwd=root,text=True,capture_output=True)
 (root/'logs'/name.replace('.py','.log')).write_text(p.stdout+p.stderr)
 print(p.stdout,end='',flush=True)
 if p.stderr:print(p.stderr,end='',file=sys.stderr,flush=True)
 record.append({'script':name,'exit_code':p.returncode,'elapsed_seconds':time.time()-start})
 (root/'results/run_status.json').write_text(json.dumps({'steps':record,'status':'FAIL' if p.returncode else ('PASS' if len(record)==3 else 'RUNNING')},indent=2)+'\n')
 if p.returncode:raise SystemExit(p.returncode)
print('PASS final-boundary fresh-source runner',flush=True)
