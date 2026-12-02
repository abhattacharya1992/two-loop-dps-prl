#!/usr/bin/env python3
"""Fresh reproduction: reads only generated local results, no frozen outputs.

Copy this directory's .py files to an empty directory and run python run_all.py.
All formula inputs are Q.1a/Q.23 transcriptions in these source files.  No file
outside the new directory, network source, serialized input or fitted target
is read.  Full formal-d source and correct six/seven-factor contacts are run.
"""
from pathlib import Path
import subprocess,sys,time,json,os

ROOT=Path(__file__).resolve().parent
TASKS=[
 ('formal_lp',['formal_lp.py']),
 ('lp_tensor',['lp_tensor.py']),
 ('ordinary_glauber_currents',['ordinary_glauber_currents.py']),
 ('lp_contacts',['lp_contacts.py']),
 ('lp_contact_compact',['lp_contact_compact.py']),
 ('p_glauber',['soft_quark_charts.py','p_glauber','--maxpow','2']),
 ('p_isotropic',['soft_quark_charts.py','p_isotropic','--maxpow','2']),
 ('p_isotropic_qQ',['soft_quark_charts.py','p_isotropic','--maxpow','3','--only','qQ']),
 ('nested_p_complement',['nested_p_complement.py']),
 ('formal_infinity_u',['formal_infinity_u.py']),
 ('v_boundary_formal',['v_boundary_formal.py']),
 ('formal_source',['formal_source.py','--contacts']),
 ('formal_contact_measures',['formal_contact_measures.py']),
 ('formal_source_ward',['formal_source_ward.py']),
 ('source_checks',['source_checks.py']),
]
def main():
    started=time.time();rows=[]
    env=dict(os.environ);env['PYTHONUNBUFFERED']='1';env['PYTHONDONTWRITEBYTECODE']='1'
    with (ROOT/'run_all.log').open('w') as master:
        def emit(line):
            print(line,flush=True);master.write(line+'\n');master.flush()
        for label,args in TASKS:
            command=[sys.executable,*args];t0=time.time()
            emit('START '+label+' :: '+' '.join(command))
            with (ROOT/(label+'.log')).open('w') as log:
                p=subprocess.Popen(command,cwd=ROOT,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,bufsize=1)
                assert p.stdout is not None
                for line in p.stdout:
                    log.write(line);log.flush();emit(label+' | '+line.rstrip('\n'))
                code=p.wait()
            rows.append({'label':label,'command':command,'exit_code':code,'seconds':round(time.time()-t0,3),'log':label+'.log'})
            (ROOT/'run_all_results.json').write_text(json.dumps({'commands':rows,'all_passed':all(r['exit_code']==0 for r in rows),'elapsed_seconds':round(time.time()-started,3)},indent=2))
            emit('END '+label+' exit='+str(code)+' seconds='+str(rows[-1]['seconds']))
            if code:
                emit('FAILED; downstream result readers were not run.')
                return code
        emit('COMPLETE: every fresh-source command returned zero.')
    return 0
if __name__=='__main__':raise SystemExit(main())
