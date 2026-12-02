#!/usr/bin/env python3
"""Evaluate the actual tensor-contracted LP H23−Wilson Z integral,
then compare independent real-axis quadrature and pole/cusp derivatives.
All widths finite; original |U−V+Z| regulator transported exactly.
"""
from derive_endpoint import *
import mpmath as mp
mp.mp.dps=55
rat=s.Rational
rec=pickle.load(open(OUT/'leading_hard23_fresh.pkl','rb'))
kk=[rat(1,3),rat(1,4),rat(1,11)];ll=[rat(1,7),rat(-1,5),rat(-1,13)];qq=[rat(1,6),rat(1,8),0]
eu=lambda a,b:sum(ai*bi for ai,bi in zip(a,b))
vals={K2:eu(kk,kk),L2:eu(ll,ll),Q2:eu(qq,qq),KL:eu(kk,ll),KQ:eu(kk,qq),LQ:eu(ll,qq),eK:-kk[0],eL:-ll[0],eQ:-qq[0],fK:-kk[1],fL:-ll[1],fQ:-qq[1],ef:0}
ss={xh:rat(3,5),y:rat(2,5),Uu:rat(7,13),Vv:rat(-2,9),chi:rat(2,7),db:rat(1,19),d:5};ss.update(vals)
for old,new in barreplace.items():
 vv=vals[old]
 if old==K2:vv-=kk[2]**2
 if old==L2:vv-=ll[2]**2
 if old==KL:vv-=kk[2]*ll[2]
 ss[new]=vv
A=2*xh*Uu-K2-L2+2*KL+s.I*db;B=-L2+s.I*db;C=-2*(1-xh)*Vv-K2+s.I*db
M=-2*y*chi-Q2-K2+2*KQ+s.I*db;NN=2*(1-y)*chi-Q2-K2+2*KQ+s.I*db
Sv=[2*xh*Vv-K2+s.I*db,-2*(1-xh)*Uu-K2-L2+2*KL+s.I*db,2*(Uu-Vv)-L2+s.I*db]
pref=s.Add(*(rec[i]['N'][2]/(A*B*C*M*NN*Sv[i]) for i in range(3)))
num=lambda ex:mp.mpc(str(s.re(ex).evalf(60)),str(s.im(ex).evalf(60)))
pref0=num(pref.xreplace(ss));h0=mp.mpf('0.6');y0=mp.mpf('0.4');eta=mp.mpf('0.37');nu=mp.mpf('1.4')
a0=num((Vv-Uu).xreplace(ss));bg=num((chi+(L2+Q2+K2+2*LQ-2*KL-2*KQ-s.I*db)/(2*y)).xreplace(ss));bw=-mp.j/23

def J(c):return mp.pi/mp.sin(mp.pi*eta)*((-c)**(-eta)-c**(-eta))
def Jp(c):return mp.diff(J,c)

def realquad(a,derivative=False):
 def fun(t):
  if derivative:return t**(-eta)*(1/(a+t-bg)**2+1/(a-t-bg)**2)
  return t**(-eta)*(1/(a+t-bg)-1/(a+t-bw)+1/(a-t-bg)-1/(a-t-bw))
 cuts=sorted(set([mp.mpf(0),mp.mpf('0.25'),mp.mpf('0.5'),mp.mpf(1),mp.mpf(2),mp.mpf(4),abs(mp.re(bg-a)),abs(mp.re(bw-a))]))+[mp.inf]
 return mp.quad(fun,cuts)
fac=pref0*nu**eta/(4*mp.pi*y0)
exact=fac*(J(bg-a0)-J(bw-a0));quad=fac*realquad(a0)
exact_pole_derivative=fac*Jp(bg-a0);quad_pole_derivative=fac*realquad(a0,True)
dh=mp.mpf('0.000001')
exact_cusp_derivative=fac*(-Jp(bg-a0)+Jp(bw-a0));quad_cusp_derivative=fac*(realquad(a0+dh)-realquad(a0-dh))/(2*dh)
rel=lambda x,z:abs(x-z)/max(1,abs(z))
assert rel(quad,exact)<mp.mpf('1e-28')
assert rel(quad_pole_derivative,exact_pole_derivative)<mp.mpf('1e-28')
assert rel(quad_cusp_derivative,exact_cusp_derivative)<mp.mpf('2e-10')
result={'scope':'actual summed leading A tensor numerator, H23−ordered-Wilson subtraction, Z integrated; U,V,chi,K,L fixed','eta':str(eta),'nu':str(nu),'delta':'1/19','wilson_sigma2':'1/23','dimension':5,'external_polarizations':'e1 f2','evanescent_momenta':True,'value':str(exact),'real_axis_quadrature':str(quad),'relative_error':str(rel(quad,exact)),'pole_derivative_error':str(rel(quad_pole_derivative,exact_pole_derivative)),'cusp_derivative_error':str(rel(quad_cusp_derivative,exact_cusp_derivative))}
(OUT/'regulated_Z_checks.json').write_text(json.dumps(result,indent=2)+'\n')
for k0,v0 in result.items():print(k0,':',v0,flush=True)
