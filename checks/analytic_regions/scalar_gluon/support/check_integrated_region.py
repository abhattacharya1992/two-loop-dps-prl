#!/usr/bin/env python3
"""New integrated source12/contact subgraph and ordinary DPS-region checks.
Checks do not establish endpoint/operator cancellation or a full amplitude.
"""
from pathlib import Path
import sys,json
import mpmath as mp
import sympy as s
HERE=Path(__file__).resolve().parent
mp.mp.dps=45
out={}
def check(name,actual,expected,tol):
 err=abs(actual-expected)/max(1,abs(expected))
 if not err<tol:raise AssertionError((name,actual,expected,err,tol))
 out[name]={'actual':mp.nstr(actual,36),'expected':mp.nstr(expected,36),'relative_to_max_1_error':mp.nstr(err,12),'tolerance':str(tol)}
 print(name,'PASS',mp.nstr(err,6),flush=True)
# Finite original width is a common complex mass; no per-slope i0 introduced.
eps=mp.mpf('.37'); M2=-1j*mp.mpf('.13'); Q2=mp.mpf('.71')
fpar=mp.quad(lambda t:(M2-Q2*t*(1-t))**(-eps),[0,.5,1])
hyp=M2**(-eps)*mp.hyp2f1(eps,1,mp.mpf('1.5'),Q2/(4*M2))
check('finite_width_bubble_Feynman_vs_hypergeometric',fpar,hyp,mp.mpf('1e-35'))
# Physical spatial regulator carried through a shift; Abel factor lives in
# original q coordinate, independently of J, before differentiating.
eta=mp.mpf('.31'); a=mp.mpf('.8'); rho=mp.mpf('.17'); c=mp.mpf('.7')
def G(J):
 aa=a+rho; bb=2*a*c+J
 return mp.exp(-a*c*c)*aa**((eta-1)/2)*mp.gamma((1-eta)/2)*mp.hyp1f1((1-eta)/2,mp.mpf('.5'),bb*bb/(4*aa))
def raw(q,J):return abs(q)**(-eta)*mp.exp(-a*(q-c)**2-rho*q*q+J*q)
g0=mp.quad(lambda q:raw(q,0),[-mp.inf,0,c,mp.inf])
g1=mp.quad(lambda q:q*raw(q,0),[-mp.inf,0,c,mp.inf])
check('transported_cusp_gaussian',g0,G(0),mp.mpf('1e-28'))
check('source_derivative_before_Abel_removal',g1,mp.diff(G,0),mp.mpf('1e-28'))
# Independent real transverse integration: exact angular Fourier integration
# followed by real radial quadrature. No fit and no generated coefficient.
a1=mp.mpf('1.3'); b1=mp.mpf('.8'); D=mp.mpf(2); q2=mp.mpf(1)
def angular(r,b):
 t=r if r<1 else 1/r
 scale=1 if r<1 else r**(-2*b)
 I0=2*mp.pi*mp.hyp2f1(b,b,1,t*t)*scale
 I1=2*mp.pi*b*t*mp.hyp2f1(b,b+1,2,t*t)*scale
 I2=2*mp.pi*b*(b+1)/2*t*t*mp.hyp2f1(b,b+2,3,t*t)*scale
 return I0,I1,(I0+I2)/2
# Avoid evaluating a divergent individual hypergeometric exactly at r=1.
def fun(r,which):
 if r==1:r+=mp.mpf('1e-48')
 i0,i1,ic2=angular(r,b1)
 return r**(1-2*a1)*(r*i1-r*r*ic2 if which==0 else -r*r*(i0-ic2))/(2*mp.pi)**2
for which in [0,1]:
 val=mp.quad(lambda t:fun(t,which),[0,.3,.75,1])+mp.quad(lambda t:fun(1/t,which)/t**2,[0,.3,.75,1])
 lam=a1+b1-D/2-1
 pref=mp.gamma(lam)*mp.gamma(D/2-a1+1)*mp.gamma(D/2-b1+1)/((4*mp.pi)**(D/2)*mp.gamma(a1)*mp.gamma(b1)*mp.gamma(D-a1-b1+2))
 expected=pref*(-mp.mpf('.5')+(lam if which==0 else 0))
 check('open_transverse_real_radial_'+str(which),val,expected,mp.mpf('3e-9'))
# Scalar J independently chosen convergent exponents; its physical diagonal
# later uses explicit meromorphic continuation, not guessed UV/IR subtraction.
a2=b2=mp.mpf('.7')
def fs(r):
 if r==1:r+=mp.mpf('1e-48')
 i0=angular(r,b2)[0]
 return r**(1-2*a2)*i0/(2*mp.pi)**2
val=mp.quad(fs,[0,.3,.75,1])+mp.quad(lambda t:fs(1/t)/t**2,[0,.3,.75,1])
expected=mp.gamma(a2+b2-1)*mp.gamma(1-a2)*mp.gamma(1-b2)/(4*mp.pi*mp.gamma(a2)*mp.gamma(b2)*mp.gamma(2-a2-b2))
check('scalar_transverse_real_radial',val,expected,mp.mpf('3e-9'))
out['scope']='Finite-width bubble and independently convergent transverse masters validated; complete graph endpoint and operator subtraction unresolved.'
out['status']='PASS'
(HERE/'integrated_checks.json').write_text(json.dumps(out,indent=2)+'\n')
