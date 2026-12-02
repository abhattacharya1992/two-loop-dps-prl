#!/usr/bin/env python3
"""Exact open-tensor convolution needed by actual quark soft-gluon numerators.

Uses dimensional meromorphic integrals with UV/IR assignments kept separate;
no renormalised full-family coefficient is manufactured from these masters.
"""
from pathlib import Path
import sympy as s
import json
ROOT=Path(__file__).resolve().parents[1]
D,eps,q2,m2,mu2=s.symbols('D epsilon q2 m2 mu2',positive=True)
a,b=s.symbols('a b')
lam=a+b-D/2-1
Tpref=s.gamma(lam)*s.gamma(D/2-a+1)*s.gamma(D/2-b+1)/( (4*s.pi)**(D/2)*s.gamma(a)*s.gamma(b)*s.gamma(D-a-b+2))*q2**(-lam)
bubble=s.gamma(2-D/2)*s.gamma(D/2-1)**2/((4*s.pi)**(D/2)*s.gamma(D-2))
Sraw=bubble*Tpref.subs({a:1,b:2-D/2})/2
Scompact=-s.gamma(3-D)*s.gamma(D/2-1)**2*s.gamma(D/2)/(2*(4*s.pi)**D*s.gamma(3*D/2-1))*q2**(D-2)
assert s.simplify(s.expand_func(Sraw/Scompact)-1)==0
assert s.simplify(lam.subs({a:1,b:2-D/2})-(2-D))==0
T11=s.factor(Tpref.subs({a:1,b:1}))
tad=s.gamma(1-D/2)/(4*s.pi)**(D/2)*m2**(D/2-1)
# Reduce tensor projections before specializing D. Coefficients multiply the
# exact formal-d T_delta and T_qq supplied by the fresh quark calculation.
summary={
 'rank_two_one_loop_prefactor':str(T11),
 'one_loop_tensor':'T11_prefactor * [-delta_ij/2+(1-D/2)q_i q_j/q2]',
 'sunset_prefactor':str(Scompact),
 'sunset_tensor':'sunset_prefactor * [-delta_ij/2+(2-D)q_i q_j/q2]',
 'tadpole':str(tad),
 'metric_trace_assignment':'delta_i_i=D, physical barred delta trace=2; external probes are kept open.',
 'UV_IR':'T11 at nonzero q is UV divergent at D=2; the tadpole is UV divergent and carries m2=-i delta as an IR scale. The massless sunset also has the L=0 infrared boundary. Its meromorphic Gamma expression is not a finite operator difference.',
 'actual_quark_G_tensor':'TF delta_ab/8 * [-CF*tadpole*T11_ij+(CF-CA/2)*sunset_ij] * T^{ij}, per orientation, before UV/IR/overlap completion; massless sunset is the meromorphic massless limit, not the exact common-delta sunset.'}

# Independent analytic sequential-convolution identity at several generic D
# avoiding all poles. This checks Gamma reduction, not a fitted coefficient.
tests=[]
for dv in [s.Rational(7,5),s.Rational(8,5),s.Rational(11,5)]:
    v=s.N((Sraw-Scompact).subs({D:dv,q2:s.Rational(7,4)}),60)
    assert abs(complex(v))<1e-45
    tests.append({'D':str(dv),'difference':str(v)})
summary['checks']=tests;summary['status']='PASS'
(ROOT/'results/transverse_tensor_convolutions.json').write_text(json.dumps(summary,indent=2)+'\n')
print('PASS: exact tensor sunset from two independent Gamma representations.')
print('No full renormalised endpoint coefficient is assigned.')
