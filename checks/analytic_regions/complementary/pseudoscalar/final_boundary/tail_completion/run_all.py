#!/usr/bin/env python3
"""Fresh-source reproduction of the evaluated pseudoscalar tail addition."""
from pathlib import Path
import subprocess,sys,json,time
root=Path(__file__).resolve().parent
(root/'results').mkdir(parents=True,exist_ok=True)
(root/'logs').mkdir(parents=True,exist_ok=True)
scripts=(
 'source/extract_tail_tensor.py',
 'source/retained_denominators.py',
 'source/weighted_h31.py',
 'source/ordered_contact_moments.py',
 'independent_kernel/kernel.py',
 'independent_kernel/boundary_distribution.py',
 'independent_kernel/ordered_v_moments.py',
)
record=[]
for name in scripts:
    command=[sys.executable,str(root/name)]
    print('RUN',name,flush=True);started=time.time()
    proc=subprocess.run(command,cwd=root,text=True,capture_output=True)
    log=root/'logs'/(Path(name).stem+'.log')
    log.write_text(proc.stdout+proc.stderr)
    print(proc.stdout,end='',flush=True)
    if proc.stderr:print(proc.stderr,end='',file=sys.stderr,flush=True)
    record.append({'script':name,'command':command,'cwd':str(root),
        'exit_code':proc.returncode,'elapsed_seconds':time.time()-started,
        'log':str(log.relative_to(root))})
    status='FAIL' if proc.returncode else ('PASS' if len(record)==len(scripts) else 'RUNNING')
    (root/'results/run_status.json').write_text(json.dumps({'steps':record,'status':status},indent=2)+'\n')
    if proc.returncode:raise SystemExit(proc.returncode)
print('PASS all 7 fresh-source tail-completion steps',flush=True)
