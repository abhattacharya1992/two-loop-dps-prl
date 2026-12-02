#!/usr/bin/env python3
"""Run the stated regional calculations in isolated directories; no matching theorem is inferred."""
from pathlib import Path
import argparse, os, shutil, subprocess, sys, json, time, tempfile
ROOT=Path(__file__).resolve().parent

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ, PYTHONHASHSEED='0', PYTHONDONTWRITEBYTECODE='1');env.pop('PYTHONOPTIMIZE',None)
    rows=[]
    def run(label,cmd,cwd,timeout=3600):
        t=time.monotonic(); print('START',label,flush=True)
        with (out/(label+'.log')).open('w') as log:
            try: rc=subprocess.run([sys.executable,*map(str,cmd)],cwd=cwd,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=timeout).returncode
            except subprocess.TimeoutExpired: rc=124
        rows.append(dict(label=label,command=list(map(str,cmd)),exit_code=rc,seconds=round(time.monotonic()-t,3)))
        (out/'execution.json').write_text(json.dumps(rows,indent=2)+'\n');print(label,'exit',rc,flush=True)
        return rc
    with tempfile.TemporaryDirectory(prefix='dps-regions-') as d:
        d=Path(d)
        rc=run('shifted_and_static',[ROOT/'run_checks.py','--output',out/'shifted_and_static'],ROOT,7200)
        for name in ('scalar_gluon','soft_currents'):
            shutil.copytree(ROOT/name,d/name,ignore=shutil.ignore_patterns('*.pdf','__pycache__'))
        rc |= run('scalar',['run_calculation.py'],d/'scalar_gluon',5400)
        for f in ('hard_tree_soft_sum.py','same_hard_soft_sum.py'):
            rc |= run(f.removesuffix('.py'),[f],d/'soft_currents',1800)
        rc |= run('complementary',[ROOT/'complementary/reproduce.py','--output',out/'complementary'],ROOT/'complementary',10800)
        for name in ('verify_quark_clifford_control.py','verify_quark_soft.py'):
            work=d/'soft_currents'
            cmd=[name]+(['--output',str(out/'quark_soft.json')] if name=='verify_quark_soft.py' else [])
            rc |= run(name.removesuffix('.py'),cmd,work,3600)
    return int(bool(rc))
if __name__=='__main__':sys.exit(main())
