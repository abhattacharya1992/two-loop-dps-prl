#!/usr/bin/env python3
"""Four real longitudinal integrals of the ACTUAL fresh A boundary tensor.
The original regulator is Fourier transformed on the real axis. Contours are
used only for Feynman rational factors at fixed real Fourier momentum.
No change of rapidity prescription. Full/barred numerator input stays generic.
"""
from derive_endpoint import *
import mpmath as mp
mp.mp.dps=50
rat=s.Rational
records=pickle.load(open(OUT/'leading_hard23_fresh.pkl','rb'))
kk=[rat(1,3),rat(1,4),rat(1,11)];ll=[rat(1,7),rat(-1,5),rat(-1,13)];qq=[rat(1,6),rat(1,8),0]
eu=lambda a,b:sum(ai*bi for ai,bi in zip(a,b))
vals={K2:eu(kk,kk),L2:eu(ll,ll),Q2:eu(qq,qq),KL:eu(kk,ll),KQ:eu(kk,qq),LQ:eu(ll,qq),eK:-kk[0],eL:-ll[0],eQ:-qq[0],fK:-kk[1],fL:-ll[1],fQ:-qq[1],ef:0}
ss={xh:rat(3,5),y:rat(2,5),d:5};ss.update(vals)
for old,new in barreplace.items():
 vv=vals[old]
 if old==K2:vv-=kk[2]**2
 if old==L2:vv-=ll[2]**2
 if old==KL:vv-=kk[2]*ll[2]
 ss[new]=vv
cv=lambda ex:mp.mpc(str(s.re(ex).evalf(60)),str(s.im(ex).evalf(60)))
h=mp.mpf('0.6');yy=mp.mpf('0.4');delta0=mp.mpf(1)/19;zet=mp.mpf(1)/23;nu=mp.mpf('1.4')
A=cv((K2+L2-2*KL).xreplace(ss))-mp.j*delta0;B=cv(L2.xreplace(ss))-mp.j*delta0;C=cv(K2.xreplace(ss))-mp.j*delta0
E=cv((Q2+K2-2*KQ).xreplace(ss))-mp.j*delta0;HH=cv((L2+Q2+K2+2*LQ-2*KL-2*KQ).xreplace(ss))-mp.j*delta0
nums=[cv(records[i]['N'][2].xreplace(ss)) for i in range(3)]
T0=A/h+C/(1-h);DD=B-T0;FG=HH+yy*E/(1-yy);FW=-2*mp.j*yy*zet
om0G=FG+yy*T0;om0W=FW+yy*T0;om1G=FG+yy*B;om1W=FW+yy*B

def exact(eta):
 ff=lambda om:(mp.j*om)**(-eta)
 df0=ff(om0G)-ff(om0W);df1=ff(om1G)-ff(om1W)
 pref=nu**eta*(2*yy)**(eta-1)/(16*h*(1-h)*E*B*mp.cos(mp.pi*eta/2))
 return -pref*((1-h)*nums[0]*df0/C+h*nums[1]*df0/A+nums[2]*(df0-df1)/DD)

def schwinger(eta):
 cs=nu**eta*2*mp.gamma(1-eta)*mp.sin(mp.pi*eta/2)/(2*mp.pi)
 p0=-(nums[0]/(h*C)+nums[1]/((1-h)*A))/(16*E*yy*B)
 p1=-nums[2]/(16*h*(1-h)*DD*E*yy*B)
 def f(t):
  ga=mp.exp(-mp.j*t*FG/(2*yy))-mp.exp(-mp.j*t*FW/(2*yy))
  e0=mp.exp(-mp.j*t*T0/2);e1=mp.exp(-mp.j*t*B/2)
  return t**(eta-1)*ga*(p0*e0+p1*(e0-e1))
 return cs*mp.quad(f,[0,1,4,16,64,256,mp.inf])
eta0=mp.mpf('0.37');answer=exact(eta0);quad=schwinger(eta0);err=abs(answer-quad)/max(1,abs(answer));assert err<mp.mpf('1e-30')
log0=mp.log(om0G/om0W);log1=mp.log(om1G/om1W)
linear=((1-h)*nums[0]*log0/C+h*nums[1]*log0/A+nums[2]*(log0-log1)/DD)/(32*h*(1-h)*yy*E*B)
small=[{'eta':str(v0),'value':str(exact(v0)),'value_over_eta':str(exact(v0)/v0)} for v0 in map(mp.mpf,['0.01','0.001','0.0001'])]
assert abs(exact(mp.mpf('1e-9'))/mp.mpf('1e-9')-linear)/max(1,abs(linear))<mp.mpf('1e-8')
result={'scope':'actual A leading ell-Glauber tensor, H23−ordered Wilson, all four original real longitudinal variables integrated','dimension':5,'evanescent_momenta':True,'eta':str(eta0),'value':str(answer),'independent_positive_Fourier_parameter_quadrature':str(quad),'relative_error':str(err),'eta_linear_coefficient':str(linear),'eta_to_zero':small,'finite_widths':{'delta':'1/19','sigma2':'1/23'},'eta_zero_at_fixed_transverse_and_widths':0}
(OUT/'integrated_boundary_checks.json').write_text(json.dumps(result,indent=2)+'\n')
for k0,v0 in result.items():print(k0,':',v0,flush=True)
