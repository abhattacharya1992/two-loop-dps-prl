#!/usr/bin/env python3
"""Evaluate remaining regulated physical-energy integral of correlated-infinity
coefficient; retains each original quadratic width and its inherited pole side.
This does NOT remove the Abel divergence in the remaining polynomial energy.
"""
from pathlib import Path
import sympy as s,mpmath as mp,json
b=Path(__file__).resolve().parent
x,z,h,w,K2,delta,E,B=s.symbols('x z h w K2 delta E B',real=True)
a=x-z;rho=w-z;Dl=-2*z*rho-z*z*K2/x**2+s.I*delta;Dlh=Dl+2*z*h;Ds=2*(1-z)*rho-z*z*K2/x**2+s.I*delta
A=(z-1)*E+2*(z+1)*B
C0=z*z*A/(4*x*a*(1-x)*Dl*Dlh*Ds)
# Compare to the independently constructed graph coefficient.
sy={n:s.Symbol(n,real=True) for n in ['x','z','h','w','K2','delta','eK','fK','gK','ef','eg','fg']};sy['I']=s.I
raw=s.sympify((b/'C0_v.txt').read_text(),locals=sy).subs({sy['eK']:E,sy['fg']:1,sy['fK']:B,sy['eg']:1})
assert s.factor(raw-C0)==0
c1=z-z*K2/(2*x*x)+s.I*delta/(2*z);c2=c1+h;c3=z+z*z*K2/(2*(1-z)*x*x)-s.I*delta/(2*(1-z))
beta=z*z*K2/(x*x)-s.I*delta
eta0=-s.I*z*z*(1-z)*A/(8*x*a*(1-x)*beta*(beta-2*h*z*(1-z)))
residue_result=-s.I*A/(32*x*a*(1-x)*(1-z)*(c3-c1)*(c3-c2))
assert s.simplify(s.factor(eta0-residue_result))==0
mp.mp.dps=55
values={'x':mp.mpf('0.63'),'z':mp.mpf('0.19'),'h':mp.mpf('0.43'),'K2':mp.mpf('0.23'),'delta':mp.mpf('0.071'),'E':mp.mpf('0.17'),'B':mp.mpf('-0.11')}
xx,zz,hh,kk,dd,ee,bb=[values[q] for q in ['x','z','h','K2','delta','E','B']];aa=xx-zz;AA=(zz-1)*ee+2*(zz+1)*bb
cc=[zz-zz*kk/(2*xx*xx)+1j*dd/(2*zz),zz-zz*kk/(2*xx*xx)+1j*dd/(2*zz)+hh,zz+zz*zz*kk/(2*(1-zz)*xx*xx)-1j*dd/(2*(1-zz))]
def coeff(t):
 dl=-2*zz*(t-zz)-zz*zz*kk/(xx*xx)+1j*dd
 ds=2*(1-zz)*(t-zz)-zz*zz*kk/(xx*xx)+1j*dd
 return zz*zz*AA/(4*xx*aa*(1-xx)*dl*(dl+2*zz*hh)*ds)
def J(eta,c):
 if eta==0:return 1j*mp.pi*mp.sign(mp.im(c))
 return mp.pi*(mp.power(-c,-eta)-mp.power(c,-eta))/mp.sin(mp.pi*eta)
nu=mp.mpf('1.7');checks=[]
for eta in [mp.mpf('0'),mp.mpf('0.27'),mp.mpf('0.61')]:
 exact=AA*mp.power(nu,eta)/(64*mp.pi*xx*aa*(1-xx)*(1-zz))*sum(J(eta,c)/mp.fprod(c-c2 for j,c2 in enumerate(cc) if j!=i) for i,c in enumerate(cc))
 # t=s^(1/(1-eta)) on each half-line removes the cusp exactly.
 power=1/(1-eta)
 def half(sg,t):
  if not t:return coeff(0)*power*mp.power(nu,eta)/(2*mp.pi)
  ww=t**power
  return coeff(sg*ww)*power*mp.power(nu,eta)/(2*mp.pi)
 observed=mp.quad(lambda tt:half(1,tt),[0,.1,.3,.7,1,2,mp.inf])+mp.quad(lambda tt:half(-1,tt),[0,.1,.3,.7,1,2,mp.inf])
 err=abs(observed-exact)/max(1,abs(exact))
 assert err<mp.mpf('1e-35'),(eta,err)
 if eta==0:
  bet=zz*zz*kk/(xx*xx)-1j*dd
  compact=-1j*zz*zz*(1-zz)*AA/(8*xx*aa*(1-xx)*bet*(bet-2*hh*zz*(1-zz)))
  assert abs(compact-exact)<mp.mpf('1e-45')
 checks.append({'eta':str(eta),'value_real':mp.nstr(mp.re(exact),40),'value_imag':mp.nstr(mp.im(exact),40),'relative_error':mp.nstr(err,10)})
report={'result':'integrated correlated-infinity coefficient, not matched amplitude','mpmath_digits':mp.mp.dps,'tolerance':'1e-35','checks':checks,'eta0_expression':str(eta0)}
(b/'correlated_infinity_checks.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
