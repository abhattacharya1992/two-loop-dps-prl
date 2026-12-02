#!/usr/bin/env python3
"""Regenerate scalar input from copied source, derive and verify all new results.
One command, no archived serialized outputs, exits nonzero on failed checks.
"""
from pathlib import Path
import subprocess,sys,time,json,platform,importlib
base=Path(__file__).resolve().parents[1]
commands=['regenerated/source/exact_scalar.py','diagnostic/derive_open.py','diagnostic/check_components.py','diagnostic/physical_correlated.py','diagnostic/sum_physical_correlated.py','diagnostic/check_tensor_form.py','diagnostic/check_physical_arc.py']
logs=base/'diagnostic/gate_logs';logs.mkdir(exist_ok=True)
status=[]
for script in commands:
 command=[sys.executable,script];start=time.time();log=logs/(Path(script).stem+'.log')
 with log.open('w') as out:
  result=subprocess.run(command,cwd=base,stdout=out,stderr=subprocess.STDOUT,timeout=600)
 row={'command':command,'cwd':str(base),'exit_status':result.returncode,'seconds':round(time.time()-start,3),'log':str(log.relative_to(base))};status.append(row)
 (base/'diagnostic/gate_status.json').write_text(json.dumps(status,indent=2)+'\n')
 print(script,'exit',result.returncode,'seconds',row['seconds'],flush=True)
 if result.returncode:raise SystemExit(result.returncode)
env={'python':sys.version,'platform':platform.platform(),'dependencies':{q:importlib.import_module(q).__version__ for q in ['sympy','numpy','mpmath']}}
(base/'diagnostic/environment.json').write_text(json.dumps(env,indent=2)+'\n')
print('PASS: diagnostic and physical correlated-arc checks; no claim of completed matched endpoint.')
