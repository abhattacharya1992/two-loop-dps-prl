#!/usr/bin/env python3
"""Source-only reproduction of the subtracted outer-tail bound."""
from pathlib import Path
import hashlib
import json
import platform
import subprocess
import sys

HERE=Path(__file__).resolve().parent
OUT=HERE/'results';OUT.mkdir(parents=True,exist_ok=True)
source=HERE/'tail_bound_check.py'
run=subprocess.run([sys.executable,str(source)],cwd=HERE,text=True,
                   stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
(OUT/'tail_bound_check.log').write_text(run.stdout)
print(run.stdout,end='')
manifest={'status':'PASS' if run.returncode==0 else 'FAIL','exit_code':run.returncode,
          'python':platform.python_version(),'source':source.name,
          'sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
          'input_policy':'Python source only; no archived results are calculation inputs.'}
if run.returncode==0:
    fresh=json.loads((OUT/'tail_bound_checks.json').read_text())
    manifest['check_count']=fresh['check_count']
    classification={'status':'INTEGRATED_OUTER_MASTER_BOUNDARY_ONLY',
      'check_count':fresh['check_count'],'scope':fresh['scope'],
      'domain':fresh['uniform_transverse_majorant']['common_domain'],
      'dimensional_continuation':fresh['dimensional_continuation'],
      'integrated_result':fresh['integrated_result'],'unresolved':fresh['unresolved'],
      'report_fragment':'tail_bound_addendum.tex'}
    (OUT/'classification.json').write_text(json.dumps(classification,indent=2)+'\n')
(OUT/'run_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
raise SystemExit(run.returncode)
