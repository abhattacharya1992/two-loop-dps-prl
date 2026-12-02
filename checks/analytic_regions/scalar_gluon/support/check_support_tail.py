#!/usr/bin/env python3
"""Evaluate an actual six-denominator scalar master beyond eta=0 support."""
from pathlib import Path
import json
import mpmath as m
m.mp.dps=55
x,z,h,y=map(m.mpf,['.6','1.4','.7','.4']); a=x-z
delta=m.mpf('.03'); eta=m.mpf('.37'); nu=m.mpf('1.2')
K=[m.mpf('.3'),m.mpf('.2')]; L=[m.mpf('-.1'),m.mpf('.25')]; q=[m.mpf('.15'),m.mpf('-.2')]
sq=lambda v:sum(t*t for t in v)
K2=sq(K); L2=sq(L); KL2=sq([K[i]-L[i] for i in range(2)]); E=sq([q[i]-K[i] for i in range(2)])
vQ=(K2-1j*delta)/(2*x)
Dk=-2*(1-x)*vQ-K2+1j*delta
Dm=2*(h-x)*(y-vQ)-E+1j*delta
Dn=2*(x-h)*(1-y+vQ)-E+1j*delta
bp=z-vQ+KL2/(2*a)-1j*delta/(2*a)
bq=z-L2/(2*z)+1j*delta/(2*z)
assert m.im(bp)>0 and m.im(bq)>0
pref=-1j/(2*x*Dk*Dm*Dn)
def J(c,et):return m.pi*((-c)**(-et)-c**(-et))/m.sin(m.pi*et)
closed=pref*nu**eta/(2*m.pi*(2*a)*(-2*z))*(J(bp,eta)-J(bq,eta))/(bp-bq)
def pole_part(t):return pref/((2*a)*(t-bp)*(-2*z)*(t-bq))
real=nu**eta/(2*m.pi)*m.quad(lambda tt:tt**(-eta)*(pole_part(tt)+pole_part(-tt)),[0,.1,1,1.15,1.25,1.32,1.4,1.5,2,10,m.inf])
err=abs(closed-real)
assert err<m.mpf('1e-35'),err
# Independent original v contour validation at generic regulator coordinate t.
records=[]
for t in map(m.mpf,['-.7','.2','1.23','2.1']):
 def original(v):
  u=t+v-z
  Dp=2*a*u-KL2+1j*delta
  Dq=2*z*(v-u)-L2+1j*delta
  D3=-2*(1-x)*v-K2+1j*delta
  DM=2*(h-x)*(y-v)-E+1j*delta
  DN=2*(x-h)*(1-y+v)-E+1j*delta
  DQ=2*x*v-K2+1j*delta
  return 1/(Dp*Dq*D3*DM*DN*DQ)
 # Resolve narrow poles by splitting at all real root locations.
 centers=[z-t+KL2/(2*a),-K2/(2*(1-x)),y-E/(2*(h-x)),-(1-y)+E/(2*(x-h)),K2/(2*x)]
 breaks=sorted(set([-10.,10.]+[float(c+off) for c in centers for off in [m.mpf('-.2'),m.mpf(0),m.mpf('.2')]]))
 vv=m.quad(original,[-m.inf]+breaks+[m.inf])/(2*m.pi)
 ee=abs(vv-pole_part(t))/max(1,abs(pole_part(t)))
 assert ee<m.mpf('1e-30'),(t,ee)
 records.append({'t':str(t),'relative_error':m.nstr(ee,15)})
# Nonzero derivative at eta=0 proves finite-eta support outside old triangle.
derivative=pref/(2*m.pi*(2*a)*(-2*z))*(-1j*m.pi/2)*(m.log(-bp)+m.log(bp)-m.log(-bq)-m.log(bq))/(bp-bq)
small=m.mpf('1e-7')
ratio=pref*nu**small/(2*m.pi*(2*a)*(-2*z))*(J(bp,small)-J(bq,small))/((bp-bq)*small)
assert abs(ratio-derivative)/max(1,abs(derivative))<m.mpf('1e-6')
out={'status':'PASS','family':'source12 hardcontact scalar master; numerator 1, not actual tensor amplitude',
     'x':str(x),'z':str(z),'h':str(h),'y':str(y),'delta':str(delta),'eta':str(eta),
     'support_eta_zero':False,'support_eta_nonzero':True,
     'closed_two_energy_integral':m.nstr(closed,45),'real_axis_quadrature':m.nstr(real,45),'absolute_error':m.nstr(err,15),
     'v_axis_checks':records,'eta_zero_value':'0','eta_derivative':m.nstr(derivative,40),
     'claim':'This nonzero O(eta) tail cannot be excluded before remaining endpoint integrations; no physical matching contribution inferred.'}
(Path(__file__).parent/'support_tail_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
