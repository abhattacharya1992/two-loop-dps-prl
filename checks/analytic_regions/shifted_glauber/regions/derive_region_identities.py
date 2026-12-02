#!/usr/bin/env python3
"""New Phase-III exact identities; writes only beside this script.

No graph census, amplitude fit, or old regression suite is rerun.  The
calculations are the longitudinal contour dissection, a coalescing UV-tail
subtraction, and actual H/A three-gluon hard remainders.
"""
from pathlib import Path
import json, time
import sympy as s

HERE=Path(__file__).resolve().parent
started=time.perf_counter()
A,B,c,w,u=s.symbols('A B c w u', positive=True)
Delta=s.symbols('Delta',positive=True)
pa=-w-A;bp=(-w+Delta)/2;bm=(-w-Delta)/2
ra=1/((pa-bp)*(pa-bm)*(pa-B))
rm=1/((bm-bp)*(bm-pa)*(bm-B))
rsum=4*(w+A+B+Delta)/(Delta*(w+A+B)*(w+Delta+2*A)*(w+Delta+2*B))
assert s.factor(ra+rm-rsum)==0
wu=u-c/u;du=1+c/u**2;Deltau=u+c/u
ru=s.factor(rsum.subs({w:wu,Delta:Deltau})*du)
ru_expected=(2*u+A+B)/((u*u+(A+B)*u-c)*(u+A)*(u+B))
assert s.factor(ru-ru_expected)==0
antideriv=s.log((u*u+(A+B)*u-c)/((u+A)*(u+B)))/(c+A*B)
assert s.factor(s.diff(antideriv,u)-ru)==0
R00=rsum.subs({A:0,B:0})
assert s.factor((R00-(1/(c*w)-1/(c*Delta))).subs(c,(Delta**2-w**2)/4))==0
up=(s.sqrt((A+B)**2+4*c)+A+B)/2
ustar=(s.sqrt((A+B)**2+4*c)-A-B)/2
assert s.simplify(up*ustar-c)==0
four=(1/(u-ustar)+1/(u+up)-1/(u+A)-1/(u+B))/(c+A*B)
assert s.simplify(four-ru)==0

eps,eta,M,C=s.symbols('epsilon eta M C',positive=True)
tail=C**(-eta)*M**(-2*eps)/(2*eps)-M**(-2*eps-2*eta)/(2*eps+2*eta)
assert s.simplify(tail.subs(eta,0))==0
tail_linear=s.simplify(s.diff(tail,eta).subs(eta,0))

# All momenta enter the H/A vertex.  Common overall couplings and f^{a1a2a3}
# are omitted.  Relative signs are fixed by the three Ward replacements.
z,v,y,t=s.symbols('z v y lambda',positive=True)
n=s.Matrix([1,0,0,1]);nb=s.Matrix([1,0,0,-1])
ex=s.Matrix([0,1,0,0]);ey=s.Matrix([0,0,1,0]);metric=s.diag(1,-1,-1,-1)
def dot(a,b):return (a.T*metric*b)[0]
k=[z*n+t*ex+t*t/(4*z)*nb,v*n,y*nb]
assert all(s.simplify(dot(p,p))==0 for p in k)
def v3_vector(i,j,pol):
    a,b=k[i],k[j];ei,ej=pol[i],pol[j]
    return dot(ei,ej)*(a-b)+dot(a+2*b,ei)*ej-dot(2*a+b,ej)*ei
def contact_h(pol):
    return s.factor(sum(dot(pol[i],pol[j])*dot(k[i]-k[j],pol[h])
                        for i,j,h in ((0,1,2),(1,2,0),(2,0,1))))
def contact_a(pol):
    return s.factor(-s.det(s.Matrix.hstack(*pol,sum(k,s.zeros(4,1)))))
def channel(i,j,h,pol,model):
    V=v3_vector(i,j,pol);p=k[i]+k[j];q=k[h];ee=pol[h]
    numerator=(dot(p,q)*dot(V,ee)-dot(V,q)*dot(p,ee) if model=='H'
               else -s.det(s.Matrix.hstack(V,ee,p,q)))
    return s.factor(numerator/dot(p,p))
hard_results=[]
for model,pol in [('H',[ex+t/(2*z)*nb,ex,ex]),('A',[ex+t/(2*z)*nb,ey,ex])]:
    assert all(s.simplify(dot(p,e))==0 for p,e in zip(k,pol))
    contact=(contact_h if model=='H' else contact_a)
    sign=1 if model=='H' else -1
    tip=[channel(i,j,h,pol,model) for i,j,h in ((0,1,2),(1,2,0),(2,0,1))]
    hard=s.factor(contact(pol)+sign*sum(tip[1:]))
    wards=[]
    for i in range(3):
        pe=pol.copy();pe[i]=k[i]
        ward=s.factor(contact(pe)+sign*sum(channel(a,b,h,pe,model)
                          for a,b,h in ((0,1,2),(1,2,0),(2,0,1))))
        assert ward==0
        wards.append(True)
    expected=(-1 if model=='H' else 1)*(t*(1+v/z)+t**3*v/(4*y*z*z))
    assert s.factor(hard-expected)==0
    hard_results.append({'model':model,'contact':str(contact(pol)),
        'channels_12_23_31':list(map(str,tip)),
        'relative_contact_channel_sign':sign,
        'collinear_reducible_channel':str(sign*tip[0]),
        'irreducible_hard_remainder':str(hard),'three_ward_checks':wards})

out={'new_calculation':True,
     'longitudinal':{'summed_residues':str(rsum),'Delta':'sqrt(w^2+4c)',
       'positive_variable':'u=(w+sqrt(w^2+4c))/2; w=u-c/u',
       'rational_measure':str(ru),'antiderivative':str(antideriv),
       'interior_pole':str(ustar),'negative_root_magnitude':str(up),
       'four_term_decomposition':str(four),
       'common_eta_weight':'nu^eta*abs(u-c/u)^(-eta)',
       'causal_master':'-2*pi*i/(c+A*B)*(log(c/(A*B))-i*pi)',
       'checks':['two upper-pole residues combine exactly','Jacobian and rational u integrand','logarithmic antiderivative','four-term endpoint decomposition','G-soft overlap 1/(c*w) is odd']},
     'longitudinal_moments':{
       'definition':'I_mn = integral da db R_eta a^m b^n / [(ab-c+i delta_g)(b-B+i delta_b)(a+A-i delta_a)]',
       'I11_exact':'J_eta + (c-i delta_g)*I00',
       'I10_width_zero_positive_offsets':'-A*I00 + (2*pi*i/B)*(H_eta-F_eta(B))',
       'I01_width_zero_positive_offsets':'B*I00 - (2*pi*i/A)*(H_eta-F_eta(A))',
       'F_eta':'nu^eta integral_0^infinity du abs(u-c/u)^(-eta)/(u+d)',
       'H_eta':'nu^eta*c^(-eta/2)*Gamma(eta/2)*Gamma(1-eta)/Gamma(1-eta/2)',
       'F_eta_laurent':'1/eta + log(nu/d) + O(eta), d>0',
       'H_eta_laurent':'2/eta + log(nu^2/c) + O(eta)',
       'scope':'Same regulator and finite causal widths before algebra. The linear-moment formula is stated after the positive-offset width limit; exact finite-width shifts are -A+i delta_a and B-i delta_b.',
       'higher_moment_warning':'Individual a^2 or b^2 masters have no common strip with this sole eta regulator: the u=0 endpoint needs Re eta>1 while the regulator cusp needs Re eta<1. Form the Ward sum or add an explicit local subtraction before continuation.'},
     'uv_tail':{'exact_combined_tail':str(tail),'eta_zero':0,'eta_linear_coefficient':str(tail_linear),
       'interpretation':'Both UV homogeneities must be retained before eta->0 at generic epsilon.'},
     'hard_three_gluon':{'momenta':['z*n+lambda*ex+lambda^2*nbar/(4*z)','v*n','y*nbar'],
       'virtualities_12_23_31':[str(s.factor(dot(k[i]+k[j],k[i]+k[j]))) for i,j in ((0,1),(1,2),(2,0))],
       'results':hard_results,
       'scope':'Actual tree vertices and one explicit physical-polarization choice; generic O(lambda) follows separately from the odd transverse-rank proof. Couplings/color omitted. A relative sign is fixed by Ward identities.'},
     'seconds':round(time.perf_counter()-started,6),'sympy':s.__version__}
(HERE/'region_identities.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'all_exact_checks_passed':True,'seconds':out['seconds'],'hard_remainders':{r['model']:r['irreducible_hard_remainder'] for r in hard_results}},indent=2))
