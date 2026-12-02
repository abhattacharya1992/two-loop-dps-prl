#!/usr/bin/env python3
"""Regenerate this pseudoscalar stream, never loading archived input results."""
from pathlib import Path
import subprocess,sys,time,json,hashlib
BASE=Path(__file__).resolve().parent
scripts=['leading_all16.py','leading_only.py','endpoint_components.py','check_endpoint_components.py','wilson_endpoint.py','reduce_wilson.py','reduce_leading.py','ward_checks.py','check_regulated_Z_integral.py','integrate_boundary.py','check_daughter_interchange.py','check_lower_operator_tensor.py','angular_operator_tensor.py','transverse_soft_overlap.py','evaluate_soft_overlap_full.py','p_transported_support.py','counterterm_tensor.py','verify_transverse_faces.py']
status=[]
for script in scripts:
 start=time.time();log=BASE/'logs'/('reproduce_'+Path(script).stem+'.log')
 with log.open('w') as fh:
  proc=subprocess.run([sys.executable,str(BASE/'source'/script)],cwd=BASE,stdout=fh,stderr=subprocess.STDOUT)
 record={'script':script,'returncode':proc.returncode,'seconds':round(time.time()-start,3),'log':str(log.relative_to(BASE))};status.append(record);print(record,flush=True)
 (BASE/'results'/'reproduction_status.json').write_text(json.dumps(status,indent=2)+'\n')
 if proc.returncode:raise SystemExit(proc.returncode)
manifest={}
for sub in ['source','results']:
 for file in sorted((BASE/sub).glob('*')):
  if file.is_file():manifest[str(file.relative_to(BASE))]=hashlib.sha256(file.read_bytes()).hexdigest()
(BASE/'results'/'fresh_output_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('All fresh pseudoscalar calculations passed.',flush=True)
