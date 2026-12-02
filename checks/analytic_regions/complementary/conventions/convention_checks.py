#!/usr/bin/env python3
"""New checks of result-independent Wilson, measure and phase conventions."""
from pathlib import Path
import json
import sympy as s

HERE=Path(__file__).resolve().parent
w1,w2,rho1,rho2,k1,k2=s.symbols('w1 w2 rho1 rho2 k1_perp k2_perp', real=True)
a=w1+s.I*rho1
b=w2+s.I*rho2
ordered_rr=(k1+k2)/((a+b)*b)-k2/(a*b)
reverse_rr=(k1+k2)/((a+b)*a)-k1/(a*b)
assert s.factor(ordered_rr+reverse_rr)==0
interior=s.factor(ordered_rr.subs({rho1:0,rho2:0}))
assert s.factor(interior-(w1*k1-w2*k2)/(w1*w2*(w1+w2)))==0
# After k1 contraction: coefficient of g_perp^{lambda nu} and R^nu.
ward_metric=s.S.One
ward_R=s.factor(-k1/w2+w1*((k1+k2)/((w1+w2)*w2)-k2/(w1*w2)))
assert s.simplify(ward_R+(k1+k2)/(w1+w2))==0

sigma,u,z,v,x=s.symbols('sigma u z v x')
quark_map=s.Matrix([x-sigma,(u+v)/2,z,v/2])
quark_det=s.factor(quark_map.jacobian([sigma,u,z,v]).det())
assert abs(quark_det)==s.Rational(1,4)
gluon_map=s.Matrix([x,v,z,v-u])
gluon_det=s.factor(gluon_map.jacobian([x,u,z,v]).det())
assert abs(gluon_det)==1

N,eps,eta=s.symbols('N eps eta', integer=False)
d=4-2*eps
D=d-2
exponent=s.simplify(-(N+D)/2+eta/4-(N-d+eta/2)/2)
assert exponent==1-N
phase_by_N={str(j):s.simplify(s.exp(s.I*s.pi*exponent).subs(N,j)) for j in [5,6,7]}
assert phase_by_N=={'5':1,'6':-1,'7':1}

# Source/hard factors and five sewn gluon propagators of the supplied I_A.
pseudo_phase=(-s.I)*1*(-s.I)*1*(-s.I)**5
assert s.simplify(pseudo_phase)==s.I
# Source, hard, opposite source/current, four seam quarks, exchange, loop.
quark_sewing_phase=(-s.I)*(-s.I)*(s.I)*(s.I)*(s.I**4)*(-s.I)*(-1)
assert s.simplify(quark_sewing_phase)==s.I
# Supplied N=-g*Tr[S...T], whereas propagator tensor in product above is +g.
quark_N_phase=-quark_sewing_phase
assert s.simplify(quark_N_phase)==-s.I

# Local gauge-kinetic source derivative only; no scalar-channel amplitude.
asym,beta0,beta1=s.symbols('a_s beta0 beta1')
Zalpha=1-beta0*asym/eps+asym**2*(beta0**2/eps**2-beta1/(2*eps))
ZHH=s.series(1+asym*s.diff(s.log(Zalpha),asym),asym,0,3).removeO()
assert s.simplify(ZHH-(1-beta0*asym/eps+asym**2*(beta0**2/eps**2-beta1/eps)))==0

out={
 'scope':'Definitions/checks independent of all endpoint coefficients.',
 'checks':{
    'Wilson_ordered_RR_terms_antisymmetric_at_additive_width':True,
    'full_B2_interior_Ward_identity':True,
    'quark_loop_Jacobian_one_quarter':True,
    'gluon_TaskI_loop_Jacobian_one':True,
    'QT18_phase_identity':True,
    'pseudoscalar_sewing_phase_plus_i':True,
    'quark_sewing_phase_minus_i_for_Q22_N':True,
    'local_action_derivative_counterterm_identity':True},
 'B2_ordered_RR':str(ordered_rr),
 'B2_interior_RR':str(interior),
 'B2_Ward':{'metric_coefficient':str(ward_metric),'R_coefficient':str(ward_R),
             'restriction':'Causal rho boundary after summing orderings; finite-rho contracted numerators retain rho contact terms.'},
 'quark_lightcone_variable_map':['Qplus=x-sigma','Qminus=(u+v)/2','ellplus=z','ellminus=v/2'],
 'quark_signed_jacobian':str(quark_det),
 'gluon_TaskI_lightcone_variable_map':['Qplus=x','Qminus=v','ellplus=z','ellminus=v-u'],
 'gluon_TaskI_signed_jacobian':str(gluon_det),
 'QT18_i_pi_exponent':str(exponent),
 'QT18_phase_N5_N6_N7':{k:str(v) for k,v in phase_by_N.items()},
 'local_action_derivative_ZHH':str(ZHH),
 'quark_normalization':'i M_6 = -i g_s^4 g_1 g_2 sum_color integral N_(rho,kappa)/D, for L_Z=+g_i Z_i bar(q) Gamma_i q and N exactly Q.22-Q.23; no orientation, beam or graph-symmetry multiplicity included.',
 'pseudoscalar_normalization':'i M_A = +i g_s^4 c_A1 c_A2 C_A^2 delta^(aa_prime) integral I_A; kernel I_A is the supplied open sewn kernel, with no polarization/color averages or beam multiplicity.',
 'normalization_status':'Algebraic sewing derived from stated Feynman rules. Full graph inventory and external-state LSZ/renormalization remain separate.'
}
(HERE/'convention_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
print('PASS: Wilson derivative terms, physical loop Jacobians and sewn phases.')
