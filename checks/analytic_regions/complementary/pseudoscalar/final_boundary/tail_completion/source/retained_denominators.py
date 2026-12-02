#!/usr/bin/env python3
"""Independent light-cone derivation of the original and retained denominators."""
from pathlib import Path
import json
import sympy as s
ROOT=Path(__file__).resolve().parents[1];(ROOT/'results').mkdir(parents=True,exist_ok=True)
h,y,v,U,Z,chi,la,delta=s.symbols('h y v U Z chi lambda delta',real=True)
K2,L2,q2,KL,Kq,Lq=s.symbols('K2 L2 q2 KL Kq Lq',real=True)
gram=s.Matrix([[K2,KL,Kq],[KL,L2,Lq],[Kq,Lq,q2]])
def vector(p,r,trans):return (p,r,s.Matrix(trans))
def add(a,b):return (a[0]+b[0],a[1]+b[1],a[2]+b[2])
def square(a):return s.expand(2*a[0]*a[1]-(a[2].T*gram*a[2])[0]+s.I*la**2*delta)
p=vector(h+la**2*(chi-Z),la**2*U,[la,-la,0])
ell=vector(la**2*Z,v-la**2*U,[0,la,0])
k=vector(1-h-la**2*chi,-v,[-la,0,0])
m=vector(-la**2*chi,y-v,[-la,0,la])
n=vector(la**2*chi,1-y+v,[la,0,-la])
A=K2+L2-2*KL-s.I*delta;B=L2-s.I*delta;C=K2-s.I*delta
E=K2+q2-2*Kq-s.I*delta;H=K2+L2+q2-2*KL-2*Kq+2*Lq-s.I*delta
dp=2*h*U-A;ds=-2*(1-h)*U-A;dl=2*v*Z-B
dm=2*(v-y)*chi-E;dn=2*(v+1-y)*chi-E;dh=2*y*(Z-chi)-H
expect={'p':dp+2*la**2*(chi-Z)*U,'S23':ds+2*la**2*(chi-Z)*U,
 'ell':dl-2*la**2*Z*U,'m':dm,'n':dn,'H23':dh-2*la**2*U*(Z-chi)}
vectors={'p':p,'S23':add(ell,k),'ell':ell,'m':m,'n':n,'H23':add(ell,m)}
checks={}
for name,vec in vectors.items():
    assert s.expand(square(vec)/la**2-expect[name])==0
    checks['original_'+name]=True
Dk=square(k)
assert s.expand(Dk-(-2*(1-h)*v-la**2*C+2*la**2*v*chi))==0
plus=s.factor(Dk.subs(chi,E/(2*(v-y))))
minus=s.factor(Dk.subs(chi,E/(2*(v+1-y))))
assert s.simplify(plus-(-2*(1-h)*v-la**2*C+la**2*v*E/(v-y)))==0
assert s.simplify(minus-(-2*(1-h)*v-la**2*C+la**2*v*E/(v+1-y)))==0
assert s.simplify(s.im(plus)-(-la**2*delta*y/(v-y)))==0
assert s.simplify(s.im(minus)-la**2*delta*(1-y)/(v+1-y))==0
w,z0=s.symbols('w z0',real=True)
assert s.factor(s.series(plus.subs(v,la**2*w)-(-2*(1-h)*la**2*w-la**2*C),la,0,4).removeO())==0
assert s.factor(s.series(minus.subs(v,la**2*w)-(-2*(1-h)*la**2*w-la**2*C),la,0,4).removeO())==0
# The originally discarded daughter correction remains at the moving Z pole.
assert s.limit((expect['p']-dp).subs(Z,z0/la**2),la,0)==-2*z0*U
checks.update({'original_k':True,'both_retained_k_residues':True,
 'inherited_positive_k_widths':True,'k_chi_correction_order_lambda4':True,
 'daughter_nonuniformity_at_original_z_order1':True})
out={'status':'PASS','checks':checks,
 'scaled_original_denominators':{name:str(s.factor(z)) for name,z in expect.items()},
 'original_k':str(Dk),'retained_k_plus':str(plus),'retained_k_minus':str(minus),
 'scope':'Only k chi slope is restored in the evaluated master. Original daughter corrections remain order one when Z~lambda^-2.'}
(ROOT/'results/retained_denominators.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS',len(checks),'original/retained denominator and nonuniform-slope checks',flush=True)
