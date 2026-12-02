#!/usr/bin/env python3
"""Rebuild the AVV proof/check outputs from Python source only."""
from pathlib import Path
from datetime import datetime,timezone
import subprocess,sys,json,hashlib

HERE=Path(__file__).resolve().parent
RESULTS=HERE/'results'
RESULTS.mkdir(parents=True,exist_ok=True)
source=HERE/'singlet_triangle_check.py'
started=datetime.now(timezone.utc).isoformat()
run=subprocess.run([sys.executable,str(source)],cwd=HERE,text=True,capture_output=True)
(RESULTS/'singlet_triangle_check.log').write_text(run.stdout+run.stderr)
manifest={'started_utc':started,'finished_utc':datetime.now(timezone.utc).isoformat(),
 'source':source.name,'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
 'exit_code':run.returncode,'external_result_inputs':[]}
if run.returncode:
    manifest['status']='FAIL'
    (RESULTS/'run_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(run.stdout+run.stderr)
    raise SystemExit(run.returncode)
fresh=json.loads((RESULTS/'singlet_triangle_checks.json').read_text())
assert fresh['status']=='PASS' and all(v['status']=='PASS' for v in fresh['checks'].values())
classification={
 'class':'Two separate massless AVV triangles with fixed hard exchange, including reverse orientations, crossed hard attachment and beam reflections',
 'actual_trace':'tr[slash(u) gamma_mu slash(u+P) gamma_lambda slash(u+p3) Gamma_A_rho]',
 'proof_inputs':'Actual full-d BMHV numerator, evaluated Beta/hypergeometric moments and fixed causal parameter contour; no anomaly coefficient imported.',
 'BMHV':fresh['BMHV'],'IR':fresh['IR'],'orientation':fresh['orientation'],
 'analyticity':fresh['analyticity'],
 'status':'COMPLETE for the nonanalytic endpoint classification of this class',
 'LP_nonanalytic_q_contribution':0,
 'analytic_hard_amplitude':'Not generally zero; complete summed hard amplitude is not claimed here.',
 'full_operator_matching':None,'full_axial_endpoint':None,
 'conditions':['Interior fractions, including their analytic induced dependence at fixed hard invariants','Nonthreshold fixed-hard-invariant fraction Jacobian x-y!=0','Nonzero hard invariants and P dot k','Physical causal sheet locally continued away from hard Landau endpoints','Physical external momenta for component verification; full-d loop algebra retained'],
 'report_fragment':'singlet_triangle_addendum.tex',
 'check_count':fresh['check_count'],'check_results':'results/singlet_triangle_checks.json',
}
(RESULTS/'classification.json').write_text(json.dumps(classification,indent=2)+'\n')
manifest.update(status='PASS',check_count=fresh['check_count'],classification='results/classification.json')
(RESULTS/'run_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('PASS:',fresh['check_count'],'fresh AVV checks; nonanalytic class established; full axial endpoint unassigned.')
