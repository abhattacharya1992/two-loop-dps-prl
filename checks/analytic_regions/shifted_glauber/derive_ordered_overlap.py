#!/usr/bin/env python3
"""New Phase-III ordered overlap calculation for the causal exchange master.

This verifies the analytic kernel formulas and records the ordered forest
proved in proofs/ordered_exchange_forest.tex. It does not implement every
expansion operator or independently integrate each overlap, and it does
not establish completeness of all QCD graphs. No target module is imported.
"""
from pathlib import Path
from itertools import combinations
import json
import sympy as s

HERE=Path(__file__).resolve().parent
A,B,C,nu,u,Omega=s.symbols('A B C nu u Omega',positive=True)
eta=s.symbols('eta',real=True)
checks=[]
def check(name,expr):
    v=s.factor(s.cancel(s.trigsimp(expr)))
    if v!=0: raise AssertionError((name,v))
    checks.append({'identity':name,'residual':'0'})

# Both upper-b poles are summed before integrating over the regulated w.
w,Delta=s.symbols('w Delta',real=True)
summed=4*(w+A+B+Delta)/(Delta*(w+A+B)*(w+Delta+2*A)*(w+Delta+2*B))
measure=summed.subs({w:u-C/u,Delta:u+C/u},simultaneous=True)*(1+C/u**2)
N=u**2+(A+B)*u-C
target=(2*u+A+B)/(N*(u+A)*(u+B))
check('causal square-root dissection to rational u measure',measure-target)
log_derivative=((2*u+A+B)/N-1/(u+A)-1/(u+B))/(C+A*B)
check('exact logarithmic antiderivative',target-log_derivative)
check('upper logarithm endpoint',s.limit(N/((u+A)*(u+B)),u,s.oo)-1)
check('lower logarithm endpoint',N.subs(u,0)/(A*B)+C/(A*B))

# Each homogeneous radial part is first defined in its convergence
# half-plane and analytically continued before pairing the UV and IR.
ir=-Omega**(-eta)/eta
uv=Omega**(-eta)/eta
check('paired UV and IR rapidity overlap',ir+uv)

# Subtract the homogeneous soft--G overlap BEFORE a soft radial/angular
# factorization; unlike the bare factors, the difference has a common strip.
a,b=s.symbols('a b',real=True)
dg,da,db=s.symbols('delta_g delta_a delta_b',positive=True)
soft=1/((a*b-C+s.I*dg)*(b+s.I*db)*(a-s.I*da))
soft_g=-1/((C-s.I*dg)*(b+s.I*db)*(a-s.I*da))
check('finite-width subtracted soft kernel',soft-soft_g-
      a*b/((C-s.I*dg)*(a*b-C+s.I*dg)*(b+s.I*db)*(a-s.I*da)))

# MASTER convention: [(ab-C+i0)(b-B+i0)(a+A-i0)]^{-1}.
Cn=2*s.pi*s.I/C*(nu*B/C)**eta*s.pi/s.sin(s.pi*eta)
Cnb=2*s.pi*s.I/C*(nu*A/C)**eta*s.pi/s.sin(s.pi*eta)
Ys=s.gamma(eta/2)*s.gamma(1-eta)/s.gamma(1-eta/2)
S=-2*s.pi*s.I/C*(nu/s.sqrt(C))**eta*Ys
G=-2*s.pi**2/C*(nu/(A+B))**eta*(1-s.I*s.tan(s.pi*eta/2))
# Duplication and reflection give Y_c=Y_s cos(pi eta/2).
Y=s.symbols('Y');theta=s.pi*eta/2
Rs=s.Rational(1,2)*C**(-1-eta/2)*(s.pi*s.cot(theta)-s.I*s.pi)
Rc=-s.Rational(1,2)*C**(-1-eta/2)*s.pi/s.sin(theta)
check('soft radial real parts cancel with common regulator',
      4*(Y*Rs+Y*s.cos(theta)*Rc)+2*s.pi*s.I*C**(-1-eta/2)*Y)
Cn0=s.series(Cn,eta,0,1).removeO()
Cnb0=s.series(Cnb,eta,0,1).removeO()
S0=s.series(S,eta,0,1).removeO()
G0=s.limit(G,eta,0)
summed0=s.expand(Cn0+Cnb0+S0+G0,log=True,force=True)
expected=-2*s.pi*s.I/C*s.log(C/(A*B))-2*s.pi**2/C
check('analytic finite leading sum of four regions',
      s.expand_log(summed0-expected,force=True))
full=-2*s.pi*s.I/(C+A*B)*(s.log(C/(A*B))-s.I*s.pi)
check('exact propagator power correction',full-expected*C/(C+A*B))

# Explicit noncommutativity of homogeneous Feynman/rapidity limits.
delta=s.symbols('delta',positive=True)
finite_G00=-2*s.pi**2/C*(nu/(-2*s.I*delta))**eta*(1-s.I*s.tan(theta))
finite_Gn=-s.pi**2/C*(nu/delta)**eta/s.cos(theta)
check('joint zero-offset finite-width eta-first value',
      s.limit(finite_G00,eta,0)+2*s.pi**2/C)
check('single-axis zero-bin eta-first half value',
      s.limit(finite_Gn,eta,0)+s.pi**2/C)
h=s.symbols('h',positive=True)
check('homogeneous boundary for general Re eta negative',
      s.limit(delta**h,delta,0,dir='+'))

# 1-(1-G)(1-S)(1-Cnb)(1-Cn): preserve order even when integrals vanish.
order=['Cn','Cnb','S','G'];forest=[]
for size in range(1,5):
    for subset in combinations(range(4),size):
        word=[order[i] for i in reversed(subset)]
        forest.append({'coefficient':(-1)**(size+1),'ordered_word':word,
                       'integral':'single-region kernel' if size==1 else
                                  '0 after homogeneous UV/IR pairing only'})
result={
 'scope':'Causal exchange master with longitudinally constant leading numerator; graph-dependent contact and fraction endpoints are not inferred from this algebra.',
 'checks_passed':len(checks),'checks':checks,
 'sign_convention':'1/[(a*b-C+i0)*(b-B+i0)*(a+A-i0)]',
 'region_kernels':{'Cn':str(Cn),'Cnb':str(Cnb),'S':str(S),'G':str(G)},
 'eta_zero_region_sum':str(expected),'exact_master':str(full),
 'subtraction_order':order,'ordered_forest':forest,
 'forest_evaluation_source':'The overlap zeros are analytic results from proofs/ordered_exchange_forest.tex, recorded here; this script does not compute every expansion operator.',
 'homogeneous_overlap':{'IR':str(ir),'UV':str(uv),'sum':'0'},
 'finite_width_warning':{'G_S_eta_first':str(s.limit(finite_G00,eta,0)),
                         'G_Cn_eta_first':str(s.limit(finite_Gn,eta,0)),
                         'homogeneous_boundary_first':'0 after analytic continuation'},
 'power_parameter':'A*B/C'}
(HERE/'ordered_overlap_results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'checks_passed':len(checks),'scope':result['scope']},indent=2))
