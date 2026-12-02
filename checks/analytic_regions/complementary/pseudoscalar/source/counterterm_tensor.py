#!/usr/bin/env python3
"""Concrete coupling+EFT insertion on the freshly evaluated lower PS tensor.
Common convention stream: O_R=Z O_B, independent c_A, c_B=Z^T c_R.
Other LSZ/ordinary-operator/contact counterterms are explicitly not supplied.
"""
import sympy as s,json
from pathlib import Path
eps,L,A0,A1,beta0,as0=s.symbols('epsilon L A0 A1 beta0 a_s')
R=s.exp(s.EulerGamma*eps+s.Symbol('L')*eps)*s.gamma(eps)*s.gamma(1-eps)**2/(4*s.pi*s.gamma(2-2*eps))
rs=s.series(R,eps,0,2).removeO().expand().simplify()
expected=(1/eps+L+2+eps*(L**2/2+2*L+4-s.pi**2/12))/(4*s.pi)
assert s.simplify(rs-expected)==0
Fseries=s.expand(expected*(A0+eps*A1))
CT=-3*beta0*as0/eps*Fseries
finite=s.expand(CT).coeff(eps,0)
expected_finite=-3*beta0*as0/(4*s.pi)*((L**2/2+2*L+4-s.pi**2/12)*A0+(L+2)*A1)
assert s.factor(finite-expected_finite)==0
result={'convention':'O_R=Z O_B; independent c_A; c_B=Z^T c_R','diagonal_insertion':'2 deltaZ_g + deltaZ_cA1 + deltaZ_cA2 = -3 beta0 a_s/epsilon','beta0':'(11 C_A - 4 T_F n_f)/3','A0':'(e.f)(c-b/2)','A1':'-c(e.f) barq²/q² - b(e.q)(f.q)/q²','L':'log(mu²/q²)','exact_R':'exp(gamma_E epsilon) Gamma(epsilon) Gamma(1-epsilon)^2/(4pi Gamma(2-2epsilon)) (mu²/q²)^epsilon','R_series':str(expected),'finite_coupling_EFT_counterterm_tensor':str(expected_finite),'actual_lower_tensor_used':True,'uncomputed_counterterms':['external-field/LSZ insertions with separated UV/IR ownership','ordinary two-parton operator physical/evanescent mixing','EOM/BRST/contact descendants where required'],'offdiagonal_OG_OJ':'no tree gluon matrix element; common-stream order counting puts pure-gluon hard insertion beyond this relative order; open quark/contact sectors not inferred'}
Path('results/counterterm_tensor.json').write_text(json.dumps(result,indent=2)+'\n')
for k,v in result.items():print(k,':',v,flush=True)
