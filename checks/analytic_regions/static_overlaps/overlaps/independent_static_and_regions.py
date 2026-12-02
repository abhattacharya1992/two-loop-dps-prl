#!/usr/bin/env python3
"""Phase II independent scalar/eikonal overlap derivation.

No repository module or stored result is imported. This script derives the
leading ultrasoft residue factors from propagators, verifies their arbitrary
fraction colour sum, and obtains analytic regulator limits of the specified
fixed-transverse one-exchange model. It does not supply full QCD numerator
coverage or the complete two-loop subtraction forest.

The fixed-transverse region series use rapidity-scale units nu=1; restoring
the common nu**eta multiplies every term before the regulator limit and
leaves the finite summed result unchanged. The report displays that scale.
"""
from pathlib import Path
import json
import sympy as s

OUT = Path(__file__).resolve().parent
z, k2, c, u = s.symbols('z k2 c u', positive=True)
eta, eps = s.symbols('eta eps')
sig = k2/(z*(1-z))

def check_zero(name, value):
    value=s.simplify(s.expand(value))
    if value != 0:
        raise ArithmeticError(f'{name}: {value}')
    return {'check':name, 'difference':'0'}

# Integral / (2*pi*i): the upper pole is -(k2)/(1-z), the lower k2/z.
# The causal positions follow from positive z and 1-z; no PV replacement.
d1=z*u-k2
d2=-(1-z)*u-k2
d1shift=z*(u+c)-k2
d2shift=(1-z)*(c-u)-k2
upper=-k2/(1-z)
lower=k2/z
tree=s.simplify((1/(-(1-z)*d1)).subs(u,upper))
branch1=s.simplify((1/(-(1-z)*d1*d1shift)).subs(u,upper))
branch2=s.simplify((-1/(z*d2*d2shift)).subs(u,lower))
parent=s.simplify((-1/(z*c*d2shift)).subs(u,lower))
weights=[z,1-z,s.Integer(1)]
weighted=[s.factor(w*r/tree) for w,r in zip(weights,[branch1,branch2,parent])]
checks=[check_zero('tree longitudinal residue',tree-1/k2)]
targets=[1/(c-sig),1/(c-sig),1/c-1/(c-sig)]
for n,(a,b) in enumerate(zip(weighted,targets),1):
    checks.append(check_zero(f'arbitrary-z attachment {n}',a-b))
t1,t2=s.symbols('T1 T2')
colour=s.factor(t1*weighted[0]+t2*weighted[1]+(t1+t2)*weighted[2])
checks.append(check_zero('arbitrary-colour one-side sum',colour-(t1+t2)/c))
no_parent=s.factor(t1*weighted[0]+t2*weighted[1]-(t1+t2)/c)
assert no_parent != 0

# Common-regulator static longitudinal model in manuscript sign conventions.
A,B=s.symbols('A B',positive=True)
nuQ=s.symbols('nu_over_Q',positive=True)
factor=-2*s.pi**2*(1-s.I*s.tan(s.pi*eta/2))*nuQ**eta
joint=lambda a,b: factor*(a+b)**(-eta)
j11,j10,j01=joint(A,B),joint(A,0),joint(0,B)
# J00 is the homogeneous scaleless prescription, not a limit of J(A,B).
parts={'DD':j11,'DP':j10-j11,'PD':j01-j11,
       'PP':-j10-j01+j11}
checks.append(check_zero('joint static sum at finite eta',sum(parts.values())))
limits={n:s.limit(v,eta,0) for n,v in parts.items()}
expected={'DD':-2*s.pi**2,'DP':0,'PD':0,'PP':2*s.pi**2}
for n in parts:
    checks.append(check_zero(f'{n} eta limit',limits[n]-expected[n]))
checks.append(check_zero('mixed term divided by eta remains',
    s.limit(parts['DP']/eta,eta,0)+2*s.pi**2*s.log((A+B)/A)))

# Full gluon denominator and arbitrary current factors remain common:
# [d1+(p1-d1)] [d2+(p2-d2)] = p1*p2 before any loop integration.
dleft,dright,pleft,pright,F=s.symbols('dL dR pL pR F')
full=F*(dleft*dright+(pleft-dleft)*dright+dleft*(pright-dright)
        +(pleft-dleft)*(pright-dright))
checks.append(check_zero('common gluon denominator retained',full-F*pleft*pright))

# Fixed A=l_T^2 one-exchange model. The Gamma reflection and duplication
# identities give Ys/Yc=sec(pi*eta/2) exactly; the real soft terms cancel.
lt2,s1,s2=s.symbols('L2 sigma1 sigma2',positive=True)
theta=s.pi*eta/2
checks.append(check_zero('soft real part after Gamma identities',
    s.cos(theta)**(-1)*s.cot(theta)-s.csc(theta)))
Ys=s.gamma(eta/2)*s.gamma(1-eta)/s.gamma(1-eta/2)
ys_series=s.series(Ys,eta,0,1).removeO().expand()
checks.append(check_zero('Ys pole and zero constant',ys_series-2/eta))
cn=-2*s.pi*s.I/lt2*(s1/lt2)**eta*s.pi/s.sin(s.pi*eta)
cnb=cn.subs(s1,s2)
soft=2*s.pi*s.I*lt2**(-1-eta/2)*Ys
glauber=2*s.pi**2/lt2*(s1+s2)**(-eta)*(1-s.I*s.tan(theta))
series={n:s.expand(s.series(v,eta,0,1).removeO())
        for n,v in [('Cn',cn),('Cnbar',cnb),('S',soft),('G',glauber)]}
pole=s.expand(sum(series.values())).coeff(eta,-1)
finite=s.expand(sum(series.values())).coeff(eta,0)
expected_lp=2*s.pi*s.I/lt2*(s.log(lt2/(s1*s2))-s.I*s.pi)
checks.append(check_zero('rapidity poles cancel',pole))
checks.append(check_zero('analytic sum for arbitrary positive offsets',
    s.expand_log(finite-expected_lp,force=True)))
exact=2*s.pi*s.I/(lt2+s1*s2)*(s.log(lt2/(s1*s2))-s.I*s.pi)
checks.append(check_zero('exact relative model power correction',
    s.cancel((expected_lp-exact)/exact)-s1*s2/lt2))

# Rapidity-log coefficient in b space, canonical b0=2 exp(-gamma_E).
Lb=s.symbols('L_b')
rap=-s.exp(eps*Lb-s.EulerGamma*eps)*s.gamma(-eps)
rap_series=s.series(rap,eps,0,2).removeO().expand()
checks.append(check_zero('finite rapidity coefficient is Lb',rap_series.coeff(eps,0)-Lb))

result={
 'scope':'scalar/eikonal one-exchange model; arbitrary interior fractions and positive offsets; not full QCD factorisation',
 'checks':checks,
 'tree_integral_divided_by_2pii':str(tree),
 'weighted_residues':[str(v) for v in weighted],
 'sigma':str(sig),
 'one_side_colour_sum':str(colour),
 'omitted_parent_defect':str(no_parent),
 'joint_parts':{n:str(v) for n,v in parts.items()},
 'joint_limits':{n:str(v) for n,v in limits.items()},
 'region_series':{n:str(v) for n,v in series.items()},
 'analytic_region_sum':str(s.expand_log(expected_lp,force=True)),
 'relative_model_power_correction':str(s1*s2/lt2),
 'rapidity_log_coefficient':str(rap_series),
 'prescriptions':['0<z<1','same exchanged-momentum routing and regulator for all attachments',
                 'J(0,0)=0 by homogeneous analytic scaleless prescription',
                 'eta limit taken only after summing at fixed epsilon',
                 'fixed-transverse expansion requires sigma1*sigma2/L2 << 1',
                 'leading transverse splitting tensor is common in the static ultrasoft expansion'],
 'limitations':['No full QCD transverse attachment sum is generated',
                'No complete graph-dependent overlap forest is implemented',
                'The gamma identity is analytic input from reflection and duplication; the subsequent series is independently evaluated']
}
(OUT/'independent_static_and_regions.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'checks_passed':len(checks),'static_sum':'0 at finite eta','region_sum':result['analytic_region_sum'],
                  'relative_power_correction':result['relative_model_power_correction'],
                  'scope':result['scope']},indent=2))
