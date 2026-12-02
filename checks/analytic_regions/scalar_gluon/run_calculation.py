#!/usr/bin/env python3
"""Regenerate scalar-only calculations; fail on every failed substantive check.

No archived serialized input is used. The symbolic inputs are source rules.
Results do not assert that the complete renormalised endpoint is evaluated.
"""
from pathlib import Path
import sys,os,json,time,subprocess,platform,importlib,argparse
ROOT=Path(__file__).resolve().parent
STEPS=[
 'regenerated/source/exact_scalar.py',
 'regenerated/source/scalar_laurent_fast.py',
 'regenerated/source/wilson_scalar.py',
 'source/check_general_components.py',
 'source/slope_distributions.py',
 'support/run_support.py',
 'operators/check_operator_ward.py',
 'operators/check_bubble_independent.py',
 'diagnostic/run_checks.py',
]
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--build-report',action='store_true');args=ap.parse_args()
 os.environ['PYTHONPATH']=os.pathsep.join([str(ROOT/'regenerated'/'source'),str(ROOT/'source'),os.environ.get('PYTHONPATH','')])
 os.environ['PYTHONHASHSEED']='0'
 out=ROOT/'outputs';out.mkdir(exist_ok=True)
 logs=out/'execution_logs';logs.mkdir(exist_ok=True)
 packages={n:getattr(importlib.import_module(n),'__version__','present') for n in ['sympy','mpmath','numpy','scipy']}
 (out/'environment.json').write_text(json.dumps({'python':sys.version,'executable':sys.executable,'platform':platform.platform(),'packages':packages},indent=2)+'\n')
 steps=STEPS+(['report/build_report.py'] if args.build_report else [])
 results=[]
 for i,script in enumerate(steps):
  command=[sys.executable,str(ROOT/script)];log=logs/(f'{i+1:02d}_'+Path(script).stem+'.log')
  start=time.monotonic()
  with log.open('w') as fh:
   cp=subprocess.run(command,cwd=ROOT,stdout=fh,stderr=subprocess.STDOUT,timeout=1800)
  entry={'command':command,'cwd':str(ROOT),'exit_status':cp.returncode,'elapsed_seconds':time.monotonic()-start,'log':str(log.relative_to(ROOT))}
  results.append(entry)
  (out/'execution_status.json').write_text(json.dumps({'complete':False,'commands':results},indent=2)+'\n')
  print(('PASS' if cp.returncode==0 else 'FAIL')+' '+script,flush=True)
  if cp.returncode:
   print(log.read_text()[-5000:],flush=True);return cp.returncode
 (out/'execution_status.json').write_text(json.dumps({'complete':True,'all_checks_passed':True,'physical_matching_established':False,'commands':results},indent=2)+'\n')
 print('All stated scalar calculations/checks regenerated. Full E_H matching remains unestablished.',flush=True)
 return 0
if __name__=='__main__':sys.exit(main())
