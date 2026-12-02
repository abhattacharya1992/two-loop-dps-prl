#!/usr/bin/env python3
"""Actual fixed-y boundary: check reduced tensor coefficient, large-v extraction,
and finite-width regulated real-axis quadrature versus evaluated 3-pole result.
"""
from pathlib import Path
import sys,pickle,json
import sympy as s,mpmath as mp
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root/'regenerated/source'))
import exact_scalar as a
with open(root/'diagnostic/physical_Cm1_compact.pkl','rb') as f:R=pickle.load(f)
with open(root/'diagnostic/physical_correlated.pkl','rb') as f:records=pickle.load(f)
w=R['variable'];P=R['numerator'];Dl,Ds,Dh=R['Dl'],R['Ds'],R['Dh']
C=P/(Dl*Ds*Dh)
assert s.Poly(s.fraction(P)[0],w,domain="EX").degree()<=1
assert not P.has(a.K2)
# Declared diagramwise cancellation and Wilson bounds.
by={(r['source'],r['hard']):r for r in records}
assert s.cancel(by[(2,0)]['Cm1']+by[(2,2)]['Cm1'])==0
assert all(r['C1']==0 and r['C0']==0 for r in records)
assert all(r['Cm1']==0 for r in records if r['hard']=='Wilson_leading')
mp.mp.dps=60
def mpc_exact(c):
 return mp.mpc(str(s.N(s.re(c),85)),str(s.N(s.im(c),85)))
def rational_w(expr):
 nn,dd=s.fraction(s.cancel(expr))
 nc=[mpc_exact(c) for c in s.Poly(nn,w,domain="EX").all_coeffs()]
 dc=[mpc_exact(c) for c in s.Poly(dd,w,domain="EX").all_coeffs()]
 return lambda z:mp.polyval(nc,z)/mp.polyval(dc,z)
def rational_uv(numer,denom):
 nc=[(mon,mpc_exact(c)) for mon,c in s.Poly(numer,a.u,a.v,domain="EX").terms()]
 dc=[(mon,mpc_exact(c)) for mon,c in s.Poly(denom,a.u,a.v,domain="EX").terms()]
 def ev(u,v):
  return sum(c*u**mon[0]*v**mon[1] for mon,c in nc)/sum(c*u**mon[0]*v**mon[1] for mon,c in dc)
 return ev
results=[]
for sector in [0,1]:
 print('starting sector',sector,flush=True)
 vals={a.x:s.Rational(2,3) if sector==0 else s.Rational(17,20),a.z:s.Rational(1,5) if sector==0 else s.Rational(7,10),a.xh:s.Rational(3,5),a.y:s.Rational(2,5),a.d:4,a.delta:s.Rational(1,19),a.K2:s.Rational(25,144),a.L2:s.Rational(74,1225),a.Q2:s.Rational(25,576),a.KL:s.Rational(1,21)-s.Rational(1,20),a.KQ:s.Rational(1,18)+s.Rational(1,32),a.LQ:s.Rational(1,42)-s.Rational(1,40),a.eK:-s.Rational(1,3),a.eL:-s.Rational(1,7),a.eQ:-s.Rational(1,6),a.fK:-s.Rational(1,3),a.fL:-s.Rational(1,7),a.fQ:-s.Rational(1,6),a.ef:-1}
 print('substitution begin',flush=True)
 cp=s.cancel(C.subs(vals));print('substitution done',flush=True);cf=rational_w(cp);pn=rational_w(P.subs(vals))
 old=sum((-1 if r['hard']=='Wilson_leading' else 1)*r['Cm1'].subs(vals) for r in records)
 assert s.cancel(old-cp)==0
 xx,zz,xhh,yy,LL,QQ,LQ,dd=[mp.mpf(str(s.N(vals[k],65))) for k in [a.x,a.z,a.xh,a.y,a.L2,a.Q2,a.LQ,a.delta]]
 roots=[zz-LL/(2*zz)+1j*dd/(2*zz),zz+LL/(2*(1-zz))-1j*dd/(2*(1-zz)),zz-yy+(QQ+LL-2*LQ)/(2*(xhh-zz))-1j*dd/(2*(xhh-zz))]
 slopeprod=(-2*zz)*2*(1-zz)*2*(xhh-zz)
 residues=[pn(c)/(slopeprod*mp.fprod(c-c2 for j,c2 in enumerate(roots) if j!=i)) for i,c in enumerate(roots)]
 assert abs(sum(residues))<mp.mpf('1e-45')*max(1,max(abs(r) for r in residues))
 nu=mp.mpf('1.3')
 for eta in [mp.mpf('0'),mp.mpf('.23'),mp.mpf('.57')]:
  print('quadrature',sector,eta,flush=True)
  def J(c):
   if eta==0:return 1j*mp.pi*mp.sign(mp.im(c))
   return mp.pi*(mp.power(-c,-eta)-mp.power(c,-eta))/mp.sin(mp.pi*eta)
  exact=mp.power(nu,eta)/(2*mp.pi)*sum(r*J(c) for r,c in zip(residues,roots))
  pw=1/(1-eta)
  def half(sg,t):return pw*mp.power(nu,eta)*cf(sg*t**pw)/(2*mp.pi)
  # map cusp to a regular endpoint; add pole-real-part breakpoints.
  extra=[]
  for c in roots:
   for rr in [-4,-2,-1,0,1,2,4]:
    point=abs(mp.re(c))+rr*abs(mp.im(c))
    if point>0:extra.append(point**(1-eta))
  breaks=sorted(set([mp.mpf(0),mp.mpf('.01'),mp.mpf('.1'),mp.mpf('.4'),mp.mpf(1),mp.mpf(3)]+extra))+[mp.inf]
  quad=sum(mp.quad(lambda t:half(sg,t),breaks) for sg in [-1,1])
  err=abs(quad-exact)/max(1,abs(exact))
  assert err<mp.mpf('1e-32'),(sector,eta,err)
  arc=-.5j*exact
  if eta==0:
   special=residues[0]/2 if sector==0 else -residues[1]/2
   assert abs(arc-special)<mp.mpf('1e-43')*max(1,abs(arc))
  results.append({'sector':sector,'eta':str(eta),'arc_real':mp.nstr(mp.re(arc),32),'arc_imag':mp.nstr(mp.im(arc),32),'quadrature_normalized_error':mp.nstr(err,9)})
 # Check coefficient against raw regenerated rational graphs at large v,
 # after original-causal-prescription and fixed-physical-y substitution.
 if sector==0:
  print('raw asymptotics',flush=True)
  with open(root/'regenerated/results/scalar_exact.pkl','rb') as f:raw=pickle.load(f)
  nums=[]
  for rr in raw['data']:
   if rr['hard']==1:continue
   nums.append(rational_uv(rr['numerator'].subs(vals),rr['denominator'].subs(vals)))
  # Wilson has independently checked zero residue, so it cannot affect limit.
  ww=mp.mpf('-.31');target=cf(ww)
  errors=[]
  for vv in [mp.mpf('1e4'),mp.mpf('1e5')]:
   plus=sum(fn(vv+ww-zz,vv) for fn in nums);minus=sum(fn(-vv+ww-zz,-vv) for fn in nums)
   estimate=vv*(plus-minus)/2
   error=abs(estimate-target)/max(1,abs(target));errors.append(error)
  assert errors[1]<mp.mpf('1e-7') and errors[1]<errors[0]/80,(errors,target)
  asymptotic={'v_values':['1e4','1e5'],'normalized_errors':[mp.nstr(e,10) for e in errors],'criterion':'final <1e-7, reduction >80'}
out={'scope':'physical fixed-y correlated-v arc only; not matched E_H','quadrature_dps':mp.mp.dps,'quadrature_tolerance':'1e-32','checks':results,'large_v_check':asymptotic,'tensor_comparison':'exact symbolic at both finite-width sample kinematics'}
(root/'diagnostic/physical_arc_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
