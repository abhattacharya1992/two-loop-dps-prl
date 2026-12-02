#!/usr/bin/env python3
"""Phase III: shifted Glauber residues at finite Feynman width.

This is a new derivation, independent of target modules and earlier scripts.
The colour/spin numerator inputs are supplied separately by the new open-current
calculations. No earlier report, script or result is changed by this program.
"""
from pathlib import Path
import json
import sympy as s

HERE=Path(__file__).resolve().parent
x=s.symbols('x',real=True)
b=1-x
A,C,delta=s.symbols('K2 L2 delta',positive=True)
H=s.symbols('KdotL',real=True)
u,c=s.symbols('u c',real=True)
B=A+2*H+C
R2=A+2*x*H+x*x*C
E=A/x+B/b
rows=[]
def check(name,expr):
    result=s.factor(s.cancel(expr))
    if result!=0:raise AssertionError((name,result))
    rows.append({'identity':name,'residual':'0'})

# All original denominators have the SAME positive Feynman width delta.
Dk=x*u-A+s.I*delta
Db=b*(c-u)-B+s.I*delta
Dkp=x*(u-c)-B+s.I*delta
Dbp=-b*u-A+s.I*delta
P=c-C+s.I*delta
upper=c-B/b+s.I*delta/b
lower=A/x-s.I*delta/x
# Each result is divided by 2*pi*i, with orientation included.
Ik=s.factor((1/(-b*Dk*Dkp)).subs(u,upper))
Ib=s.factor((-1/(x*Db*Dbp)).subs(u,lower))
Ip=s.factor((1/(-b*Dk*P)).subs(u,upper))
Ec=c-E+s.I*delta/(x*b)
Cc=c-C+s.I*delta
check('branch 1 finite-width residue',x*Ik-1/((B-s.I*delta)*Ec))
check('branch 2 finite-width residue',b*Ib-1/((A-s.I*delta)*Ec))
check('parent finite-width residue',Ip+1/(x*b*Ec*Cc))
check('energy gap is relative transverse square',E-C-R2/(x*b))
parent_width=R2-s.I*delta*(1-x*b)
check('causal parent partial fractions with correct widths',
      Ip-(1/Cc-1/Ec)/parent_width)
naive=s.factor(Ip-(1/Cc-1/Ec)/R2)
assert naive!=0

# Current coefficient sum and its fully shifted numerator dependence.
t1,t2,tp=s.symbols('T1 T2 Tp',commutative=True)
fplus,fzero,fp=s.symbols('Phi_KplusL Phi_K Phi_parent')
dc=t1*fplus+t2*fzero
current=dc/Ec+tp*fp*(1/Cc-1/Ec)
check('spectral sum',current-((dc-tp*fp)/Ec+tp*fp/Cc))
check('static coherence at zero transverse exchange',
      (current.subs({C:0,H:0,fplus:fzero,fp:fzero,tp:t1+t2,delta:0})
       -(t1+t2)*fzero/c))

# Joint causal kernel: w=a-c leaves |w|^{-eta} constant on the c contour.
eta=s.symbols('eta',positive=True)
theta=s.pi*eta/2
phase_ratio=(1-s.exp(-s.I*s.pi*eta))/s.sin(s.pi*eta)
check('two half-axis Euler integrals',
      s.trigsimp(s.expand_complex(phase_ratio)
                 -s.sin(s.pi*eta)/(1+s.cos(s.pi*eta))-s.I))
t=s.symbols('theta',real=True)
check('Euler coefficient equals tangent of half angle',
      s.trigsimp(s.expand_trig((1-s.cos(2*t))*s.cos(t)-s.sin(2*t)*s.sin(t))))
S,G,nu=s.symbols('S Gamma nu',positive=True)
z=S-s.I*G
joint=-2*s.pi**2*(nu/z)**eta*(1-s.I*s.tan(theta))
check('finite-width eta limit independent of offset and width',
      s.limit(joint,eta,0)+2*s.pi**2)

# Finite differences remove the relative-momentum singularity. The integral
# representations and positive-quadratic bounds are proved in the report.
z0,r1,r2=s.symbols('z0 rho1 rho2',positive=True)
f=lambda z:z**(-eta)
single=f(z0)-f(z0+r1)
double=f(z0)-f(z0+r1)-f(z0+r2)+f(z0+r1+r2)
check('single difference vanishes at eta zero',s.limit(single,eta,0))
check('double difference vanishes at eta zero',s.limit(double,eta,0))
check('single derivative coefficient',s.diff(single,r1)-eta*(z0+r1)**(-1-eta))
check('double mixed derivative coefficient',
      s.diff(double,r1,r2)-eta*(eta+1)*(z0+r1+r2)**(-2-eta))

# The four daughter-pair shifts after the K change of variable.
K,L,q=s.symbols('K L q')
first=[K+L,K]
second=[q-K-L,q-K]
pair_shifts=[]
for i in range(2):
    for j in range(2):
        total=s.expand(first[i]+second[j])
        expected={(0,0):q,(0,1):q+L,(1,0):q-L,(1,1):q}[(i,j)]
        check(f'daughter-pair convolution {i+1}{j+1}',total-expected)
        pair_shifts.append({'pair':f'{i+1}{j+1}','argument':str(total)})
CR1,CR2,CA,phase=s.symbols('CR1 CR2 CA phase',real=True)
Delta=CR1+CR2-CA
colour=-CR1-CR2+Delta*s.cos(phase)
check('coherent colour decomposition',colour-(Delta*(s.cos(phase)-1)-CA))

# Dimensional Fourier integral in the explicit MS-bar measure.
eps,Lb=s.symbols('epsilon L_b')
rap=-s.exp(eps*(Lb-s.EulerGamma))*s.gamma(-eps)
expansion=s.series(rap,eps,0,2).removeO().expand()
check('canonical Fourier finite term',expansion.coeff(eps,0)-Lb)
check('canonical Fourier linear epsilon coefficient',
      expansion.coeff(eps,1)-(Lb**2+s.zeta(2))/2)

result={'scope':'New finite-prescription shifted-current residue and causal-kernel identities; full QCD numerator and endpoint proofs are separate phase3 files.',
        'assumptions':['0<x<1','A=|K|^2, C=|L|^2, H=K.L with Euclidean Gram constraints',
                       'positive original Feynman widths','0<Re eta<1 before continuation',
                       'eta limit before dimensional Laurent expansion'],
        'checks':rows,'checks_passed':len(rows),
        'residues_divided_by_2pii':{'branch1':str(Ik),'branch2':str(Ib),'parent':str(Ip)},
        'energy_offset':str(E),'parent_relative_square':str(R2),
        'parent_transverse_finite_width':str(parent_width),
        'negative_control_naive_partial_fraction_defect':str(naive),
        'joint_finite_width':str(joint),'pair_shifts':pair_shifts,
        'fourier_rapidity_coefficient':str(expansion)}
(HERE/'causal_glauber_results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'checks_passed':len(rows),'negative_control_detected':naive!=0,
                  'scope':result['scope']},indent=2))
