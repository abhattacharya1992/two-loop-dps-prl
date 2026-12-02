#!/usr/bin/env python3
"""Export the separate audit record without modifying convention exports."""
from pathlib import Path
import json, hashlib

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
checks=json.loads((HERE/'audit_checks.json').read_text())
inputs=[
 'source/glauber_longitudinal_masters.py',
 'source/shifted_soft_quark_tadpole.py',
 'source/quark_transverse_soft_overlap.py',
 'source/residual_soft_quark_check.py',
 'pseudoscalar/transverse_soft_addendum.tex',
 'pseudoscalar/pseudoscalar_complement.tex',
 'quark/lp_tensor_results.json',
 'quark/p_isotropic_qQ_results.json',
 'quark/nested_p_complement.py',
 'report/residual_soft_quark_addendum.tex',
]
findings=[
 {
  'id':'A01','subject':'Four-longitudinal Glauber master','status':'validated',
  'result':'Causal residue signs, Schwinger determinant and principal branches agree with independent derivation.',
  'details':['chi residue +i/(2E)','source12 U,V residues -i/(2h),+i/(2C)','Schwinger determinant -8h(1-h)(1-y)','i*Omega in right half-plane at positive widths','D=0 handled by combined divided difference'],
 },
 {
  'id':'A02','subject':'Earlier unpartitioned single-loop UV bound','status':'correction_required',
  'severity':'Overstated bound; supported convergence strip survives correction',
  'counterexample':'Fixed L, K->infinity, Re eta>0: Omega1W stays finite and produces a nonzero unweighted K^-2 tail.',
  'safe_radial_bound':'rho^(-1-2 Re epsilon+2|Re eta|)',
  'subtraction':'The explicit L-soft extension cancels the leading unweighted tail.',
 },
 {
  'id':'A03','subject':'Uniform causal-width limit of (1-T_L)G','status':'validated_with_explicit_conditions',
  'conditions':{'q_squared':'strictly positive','fractions':'fixed compact subset of (0,1)','width_path':'delta>0; zeta=kappa*delta; kappa in a compact positive interval','strip':'real 0<epsilon<1/4; |Re eta|<theta<epsilon; 4epsilon+2theta<1; subsequent meromorphic continuation'},
  'bounds':checks['PS_uniform_majorants'],
  'hierarchy_qualification':'Use strict l<c0*r or r<c0*l; comparable radii and K-L diagonal treated separately.',
  'result':'Uniform transverse majorant permits causal boundary and eta derivatives for this explicitly subtracted four-longitudinal master; its rapidity finite part is zero.',
  'not_proved':['Arbitrary width-path independence','Full-family endpoint or forest closure','Moving original-coordinate Abel boundary through earlier numerator differentiation or longitudinal expansion'],
 },
 {
  'id':'A04','subject':'Isolated shifted soft-quark tadpole','status':'validated_as_ordered_subintegral',
  'branch':'Rotation m2 -> -i delta avoids hypergeometric cut [1,infinity).',
  'massless_limit':'At fixed nonzero c and Re(d/2-1)>0 the leading branch has 1/Gamma(eta/2), hence O(eta) at generic epsilon.',
  'eta_first':'Finite-width eta=0 retains -i Gamma(1-d/2)/(4pi)^(d/2)*(m2)^(d/2-1).',
  'nonuniformity':'Fixed-c expansion is not uniform at W=x/lambda^2; this cusp meets the Q pole at K^2=2x^2/lambda^2.',
 },
 {
  'id':'A05','subject':'Unsubtracted massless shifted residual W,K','status':'actual_subtraction_or_continuation_required',
  'severity':'Blocks dominated-interchange argument promoting isolated O(eta) to integrated chart zero',
  'actual_component':checks['physical_component'],
  'conditions':checks['shifted_residual_conditions'],
  'nonzero_coefficients':{'small_K_W_x_half':'-i*x^p/[4*(K^2-i delta)^2]','correlated_UV_W_x_half':'lambda^(2p)*(K^2)^(p-2)*(p-1)/4*[-tan(pi*p/2)+i]'},
  'missing_matrix_elements':[
   {'name':'Actual residual K-soft overlap of isotropic soft-p qQ chart','value':None},
   {'name':'Correlated W~K^2 UV overlap and extension counterterms','value':None},
   {'name':'Joint meromorphic continuation or equivalent forest argument preserving transported regulator','value':None}],
  'distinction':'Evaluated G/L-soft overlaps do not evaluate these isotropic soft-p residual boundaries.',
  'not_inferred':'No nonzero physical endpoint or failure of a correctly completed meromorphic calculation is inferred.',
 },
 {
  'id':'A06','subject':'Later finite-width eta=0 residual T21','status':'validated_as_narrower_ordered_object',
  'W_residue':'-i(1-x)/(2C^2)','opposite_residue':'+i/(2E)',
  'fixed_nonzero_q_behavior':'(-i delta)^(1-2epsilon)',
  'uniform_tensor_bound':'C_epsilon delta^(1-2epsilon)/(delta+q^2)',
  'compact_test_bound':'O(delta^(1-3epsilon)), 0<epsilon<1/3, dimensionally continued transverse measure',
  'not_inferred':'Does not exchange earlier massless and rapidity-regulated residual integrals.',
 },
 {
  'id':'A07','subject':'Actual local axial insertion into lower matrix element','status':'evaluated_local_insertion_only',
  'normalization':'M_low_AA=-T_F delta_ab U_AA/4',
  'BMHV_tensor':'U_AA=U_VV+2epsilon H P11',
  'counterterm':'delta5 M_low_AA=-8C_F a_s M_low_AA=2C_F T_F a_s delta_ab*(U_VV+2epsilon H P11)',
  'finite_evanescent_contact':'+C_F T_F a_s delta_ab H/pi',
  'epsilon_depth':'Keep exact P11 and U through subsequent pole multiplication.',
  'locality':'Current counterterm is local; the full lower matrix element retains nonlocal U_VV. Only the displayed evanescent-times-pole difference is a q-independent contact at epsilon=0.',
  'complete_axial_endpoint':None,
 },
]
record={
 'title':'Independent causal and convergence audit of the complementary continuation',
 'date':'2026-11-30',
 'scope':{'authorized_data':'Current continuation and supplied blind_dps only','completed_convention_files_modified':False,'prohibited_project_or_memory_inputs_used':False,'scalar_endpoint_recalculated':False,'complete_endpoint_claim':False},
 'input_snapshots':[{'path':v,'sha256':hashlib.sha256((ROOT/v).read_bytes()).hexdigest()} for v in inputs],
 'findings':findings,
 'checks':{'file':'audit_checks.json','count':checks['check_count'],'status':checks['status'],'log':'audit_checks.log'},
 'report':'audit_notes.tex',
}
(HERE/'audit_notes.json').write_text(json.dumps(record,indent=2)+'\n')
print('Wrote audit_notes.json:',len(findings),'findings;',checks['check_count'],'checks PASS.')
