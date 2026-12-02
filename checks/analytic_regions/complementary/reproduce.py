#!/usr/bin/env python3
"""Reproduce the new calculation from source in a previously empty directory.

Usage: python reproduce.py [--output /absolute/new/directory]
No archived .pkl or .json output is copied into the execution directory.
Independent quark, pseudoscalar and convention streams run concurrently;
each stream preserves its internal dependency order. A failing command
causes a nonzero final exit status. This is verification, not a matching proof.
"""
from pathlib import Path
import argparse, concurrent.futures, datetime, hashlib, importlib.metadata
import json, os, platform, shutil, subprocess, sys, threading, time

ROOT=Path(__file__).resolve().parent
lock=threading.Lock()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    work=(args.output or ROOT/'reproduction'/('clean_'+stamp)).resolve()
    if work.exists() and any(work.iterdir()):
        raise SystemExit('Refusing a nonempty output directory; choose a fresh path.')
    work.mkdir(parents=True,exist_ok=True)
    (work/'logs').mkdir();(work/'results').mkdir()
    hashes={}
    def copy_python(sub):
        for p in sorted((ROOT/sub).rglob('*.py')):
            if '__pycache__' in p.parts: continue
            rel=p.relative_to(ROOT); target=work/rel
            target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(p,target)
            hashes[str(rel)]=hashlib.sha256(p.read_bytes()).hexdigest()
        (work/'source_sha256.json').write_text(json.dumps(hashes,indent=2)+'\n')
    for sub in ['quark','pseudoscalar','conventions']:
        copy_python(sub)
    for sub in ['pseudoscalar/results','pseudoscalar/logs']:
        (work/sub).mkdir(parents=True,exist_ok=True)
    env=dict(os.environ);env['PYTHONUNBUFFERED']='1';env['PYTHONDONTWRITEBYTECODE']='1'
    packages={p:importlib.metadata.version(p) for p in ['sympy','mpmath','numpy','scipy']}
    (work/'environment.json').write_text(json.dumps({
        'python':sys.version,'executable':sys.executable,'platform':platform.platform(),
        'packages':packages,'started_utc':stamp,'source_only_stage':True,
        'archived_serialized_inputs_copied':False},indent=2)+'\n')
    records=[]
    def command(label,argv,cwd):
        start=time.time();log=work/'logs'/(label+'.log')
        with lock:print('START '+label,flush=True)
        with log.open('w') as out:
            cp=subprocess.run([sys.executable,*argv],cwd=work/cwd,env=env,
                              stdout=out,stderr=subprocess.STDOUT)
        row={'label':label,'command':[sys.executable,*argv],
             'cwd':str(Path(cwd)),'exit_code':cp.returncode,
             'elapsed_seconds':round(time.time()-start,3),
             'log':str(log.relative_to(work))}
        with lock:
            records.append(row)
            (work/'execution.json').write_text(json.dumps(records,indent=2)+'\n')
            print('END '+label+' exit='+str(cp.returncode)+' seconds='+str(row['elapsed_seconds']),flush=True)
        if cp.returncode:raise RuntimeError('Failed '+label+'; inspect '+str(log))
    def convention_stream():
        for name in ['formal_axial_algebra.py','convention_checks.py','axial_glauber_tensor.py','export_records.py']:
            command('conventions_'+Path(name).stem,[name],'conventions')
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        tasks=[pool.submit(command,'quark',['run_all.py'],'quark'),
               pool.submit(command,'pseudoscalar',['run_all.py'],'pseudoscalar'),
               pool.submit(convention_stream)]
        failures=[]
        for task in tasks:
            try:task.result()
            except Exception as exc:failures.append(str(exc))
    if failures:
        (work/'verdict.json').write_text(json.dumps({'checks_passed':False,'failures':failures},indent=2)+'\n')
        raise SystemExit('\n'.join(failures))

    # Root cross-stream integrations depend on the freshly generated definitions.
    # Copy source only at this stage; every output is newly generated here.
    copy_python('source')
    for p in sorted((work/'source').glob('*.py')):
        command('root_'+p.stem,[str(p.relative_to(work))],'.')
    # These independent audits require the freshly generated open Q tensor.
    # They are sequenced after the calculation, never seeded from old JSON.
    for name in ['audit_checks.py','residual_k_soft_checks.py']:
        command('audit_'+Path(name).stem,[name],'conventions')
    # These final boundary classes are distinct from the core endpoint charts.
    for sub,script,label in [
        ('pseudoscalar/final_boundary','run_all.py','pseudoscalar_original_boundary'),
        ('pseudoscalar/final_boundary/longitudinal_completion','run_all.py','pseudoscalar_four_longitudinal'),
        ('pseudoscalar/final_boundary/tail_completion','run_all.py','pseudoscalar_tail_contacts'),
        ('conventions/pseudoscalar_transverse_boundary','run_checks.py','pseudoscalar_transverse_boundary'),
        ('conventions/pseudoscalar_tail_bound','run_checks.py','pseudoscalar_tail_bound'),
        ('conventions/singlet_triangle','run_checks.py','axial_singlet_triangle')]:
        (work/sub/'results').mkdir(parents=True,exist_ok=True)
        (work/sub/'logs').mkdir(parents=True,exist_ok=True)
        command(label,[script],sub)
    verdict={'checks_passed':True,'commands':len(records),
        'scientific_verdict':'PARTIAL: passing checks do not establish E_VV, E_ax or E_ps.',
        'completed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'work_directory':str(work)}
    (work/'verdict.json').write_text(json.dumps(verdict,indent=2)+'\n')
    if not (ROOT/'FREEZE_RECORD.json').exists():
        (ROOT/'results'/'latest_reproduction.json').write_text(json.dumps(verdict,indent=2)+'\n')
    print(json.dumps(verdict,indent=2),flush=True)

if __name__=='__main__':main()
