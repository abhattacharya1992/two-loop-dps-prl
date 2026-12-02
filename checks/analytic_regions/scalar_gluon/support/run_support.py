#!/usr/bin/env python3
from pathlib import Path
import subprocess,sys,json,platform,importlib,time
HERE=Path(__file__).resolve().parent
scripts=['derive_support.py','bubble_tensor.py','outer_bubble.py','check_integrated_region.py','check_support_tail.py']
records=[]
for script in scripts:
 start=time.monotonic(); result=subprocess.run([sys.executable,str(HERE/script)],cwd=HERE,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
 (HERE/(script.removesuffix('.py')+'.log')).write_text(result.stdout)
 records.append({'command':[sys.executable,script],'exit_status':result.returncode,'duration_seconds':round(time.monotonic()-start,3)})
 print(script,'exit',result.returncode,flush=True)
 if result.returncode:
  print(result.stdout);(HERE/'execution_status.json').write_text(json.dumps(records,indent=2)+'\n');raise SystemExit(result.returncode)
(HERE/'execution_status.json').write_text(json.dumps(records,indent=2)+'\n')
env={'python':sys.version,'platform':platform.platform(),'dependencies':{n:importlib.import_module(n).__version__ for n in ['sympy','mpmath','numpy','scipy']}}
(HERE/'environment.json').write_text(json.dumps(env,indent=2)+'\n')
print('PASS: all support and scoped integral gates; unresolved endpoint status unchanged.')
