#!/usr/bin/env python3
"""Export the new restricted-chart addendum separately from completed files."""
from pathlib import Path
import json,hashlib

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
c=json.loads((HERE/'residual_k_soft_checks.json').read_text())
inputs=['source/shifted_soft_quark_tadpole.py','quark/lp_tensor_results.json',
        'quark/p_isotropic_qQ_results.json','report/residual_soft_quark_addendum.tex']
data={
 'title':'Actual K-soft subtraction of the isotropic-p reduced chart',
 'date':'2026-11-30',
 'scope':{
  'completed_conventions_or_audit_modified':False,
  'current_continuation_only':True,
  'scalar_endpoint_repeated':False,
  'finite_redefinition_introduced':False,
  'fixed_parameters':'q²>0; interior x,y; lambda>0; same original causal width and translated rapidity argument',
 },
 'input_snapshots':[{'path':v,'sha256':hashlib.sha256((ROOT/v).read_bytes()).hexdigest()} for v in inputs],
 'actual_tensor':c['actual_tensor'],
 'definitions':{
  'D':'2-2epsilon','p':'D-eta','a_delta':'-i delta','C':'K²+a_delta',
  'Dr':'-2(1-x)W-C','DQ':'2xW-C','E':'(q-K)²+a_delta',
  'original_regulator':'nu^eta |x-lambda²W+lambda(Z+U)|^(-eta)',
  'R_delta':'i/2 * integral_K^MS T(K,q-K)/E * integral_W I_delta^MS(x-lambda²W)/(Dr DQ²)',
  'actual_qQ_factor':'Same previously identified -D and common graph color/coupling/phase factors multiply R_delta and its subtraction.',
 },
 'exact_W':{
  'w0':'x/lambda²','c_minus':'-C/[2(1-x)]-w0','c_plus':'C/(2x)-w0',
  'J_z':'pi*((-c)^(-z)-c^(-z))/sin(pi*z)',
  'F_p':'-lambda^(2p)/(2pi)*{(1-x)/(2C²)*[J_-p(c_minus)-J_-p(c_plus)]+Jprime_-p(c_plus)/(4xC)}',
  'small_C':'-i(1-x)x^p/(2C²)-i p lambda² x^(p-1)/(4C)+O(1)',
  'finite_mass_small_C':'-i(1-x)I_delta(x)/(2C²)-i lambda² I_delta_prime(x)/(4C)+O(1)',
 },
 'angular_reduction':c['angular_reduction'],
 'subtraction':{
  'definition':'T_K[H_delta F_delta]=A0*K²*[-i(1-x) I_delta^MS(x)/(2C²)]',
  'A0':'[-T_delta/q²+2T_qq/(q²)²]/D',
  'regulator_rule':'Distributional translation expansion of the original absolute value; leading term is I_delta(x), not |x|^-eta times an unshifted tadpole.',
  'global_extension':'Actual leading homogeneous even K-soft coefficient with original widths retained; no adjustable finite part.',
 },
 'uniform_comparison':{
  'K_zero':['delta*K²/|K²-i delta|² <= 1/2','K⁴/|K²-i delta|² <= 1','K²/|K²-i delta| <= 1'],
  'cusp_scaling':'I_delta(sqrt(delta)*u)=delta^(p/2)*Phi(u); first shift derivative scales delta^((p-1)/2)',
  'away_cusp_remainder':'O(delta*|a|^(p-2))+O(delta^(d/2-1)*|a|^(-eta)) with derivative versions',
  'cusp_regularities':'Uniform local C^(1,alpha), 0<alpha<inf Re p-1; convergence in smaller Holder exponent.',
  'double_pole':'Subtract f(Wq)+fprime(Wq)(W-Wq); remainder divided by squared pole is |W-Wq|^(alpha-1), integrable.',
  'q_shell':'bounded by const*((K-|q|)²+delta)^((D-2)/2) <= const*|K-|q||^(D-2)',
 },
 'convergence':c['convergence'],
 'overlap':c['K_soft_overlap'],
 'ordered_eta_zero_after_subtraction':c['ordered_eta_zero_after_subtraction'],
 'isolated_Abel':{
  'factor':'exp[-tau*(x+lambda Z)²], original coordinate and original tau retained',
  'absolute_domain':'2<Re d<min(3,2+Re eta), 0<Re eta<1, finite delta',
  'bound':'Energy integral O(log R/R), bulk spatial radial degree R^(d-3-eta)log R, cusp plane controlled by d<3.',
  'order':'Remove tau on original real domain by dominated convergence before Wick rotation, then meromorphically continue the isolated soft-loop identity.',
  'full_QT13_joint_exchange_proved':False,
 },
 'result':{
  'status':'COMPLETE for explicitly K-soft-subtracted reduced chart',
  'theorem_label':'eq:rk-subtracted-zero',
  'overlap_label':'eq:rk-overlap',
  'rapidity_finite_part':0,
  'justification':'Common strip and uniform causal comparison after actual subtraction; remaining integral analytic at eta=0 and independently evaluated prefactor is O(eta).',
  'meromorphic_continuation':'Only after proof in the explicit strip; epsilon tensors and poles retained exactly.',
  'full_vector_endpoint':None,'full_axial_endpoint':None,
 },
 'remaining_matrix_elements_or_comparisons':[
  {'name':'Other isotropic-p and soft-quark graph/contact classes','value':None},
  {'name':'Original D_ell subleading width/contact remainders','value':None},
  {'name':'Global full-family forest and operator incidences','value':None},
  {'name':'Full original QT.13 Abel/source/region exchange','value':None},
  {'name':'Further joint lambda-to-zero/rapidity/Abel interchange','value':None},
 ],
 'verification':{'status':c['status'],'count':c['check_count'],'script':'residual_k_soft_checks.py','results':'residual_k_soft_checks.json','log':'residual_k_soft_checks.log'},
 'report':'residual_k_soft_addendum.tex',
}
(HERE/'residual_k_soft_addendum.json').write_text(json.dumps(data,indent=2)+'\n')
print('Exported restricted K-soft chart:',c['check_count'],'checks PASS; full endpoints unassigned.')
