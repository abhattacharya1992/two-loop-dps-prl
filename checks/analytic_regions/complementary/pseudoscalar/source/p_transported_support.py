#!/usr/bin/env python3
"""Actual transported p-soft regulator and source support.
The source23 marginal V boundary is explicitly labeled; it is not promoted
to a proof of the absent longitudinal-infinity overlap.
"""
from derive_endpoint import *
import mpmath as mp
mp.mp.dps=50
rat=s.Rational
rec=pickle.load(open(OUT/'leading_hard23_fresh.pkl','rb'))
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
h=mp.mpf('.6');yy=mp.mpf('.4');delta0=mp.mpf(1)/19;zet=mp.mpf(1)/23;eta=mp.mpf('.37');nu=mp.mpf('1.4');ashift=mp.mpf('.7')
A=cv((K2+L2-2*KL).xreplace(ss))-mp.j*delta0;B=cv(L2.xreplace(ss))-mp.j*delta0;C=cv(K2.xreplace(ss))-mp.j*delta0
E=cv((Q2+K2-2*KQ).xreplace(ss))-mp.j*delta0;HH=cv((L2+Q2+K2+2*LQ-2*KL-2*KQ).xreplace(ss))-mp.j*delta0
N=[cv(rec[i]['N'][2].xreplace(ss)) for i in range(3)]
U0=mp.mpf('.53')
f31=lambda vv:1/((-2*(1-h)*vv-C)*(2*(U0-vv)-B))
vp1=-C/(2*(1-h));vp2=U0-B/2
cuts=sorted(set([mp.mpf(-2),mp.mpf(-1),mp.mpf(0),mp.mpf(1),mp.mpf(2)]+[mp.re(pp)+sgn*abs(mp.im(pp)) for pp in [vp1,vp2] for sgn in [-2,0,2]]))
i31=mp.quad(f31,[-mp.inf]+cuts+[mp.inf])/(2*mp.pi)
assert abs(i31)<mp.mpf('1e-40')
Vpole=-C/(2*(1-h));half=-mp.j/(4*(1-h))
Vcut=lambda rr:-1/(4*mp.pi*(1-h))*(mp.log(rr-Vpole)-mp.log(-rr-Vpole))
assert abs(Vcut(mp.mpf('1e12'))-half)<mp.mpf('1e-12')
OH=HH+yy*A/h-2*yy*ashift;OW=E+yy*A/h-2*mp.j*yy*zet-2*yy*ashift
closed=-nu**eta*(2*yy)**(eta-1)/(16*E*B*mp.cos(mp.pi*eta/2))*(N[0]/(h*C)+N[1]/(2*(1-h)*A))*((mp.j*OH)**(-eta)-(mp.j*OW)**(-eta))
cf=nu**eta*2*mp.gamma(1-eta)*mp.sin(mp.pi*eta/2)/(2*mp.pi)
co=-N[0]/(16*E*yy*h*C*B)-N[1]/(32*E*yy*(1-h)*A*B)
ft=lambda t:t**(eta-1)*co*(mp.exp(-mp.j*t*OH/(2*yy))-mp.exp(-mp.j*t*OW/(2*yy)))
quad=cf*mp.quad(ft,[0,1,4,16,64,256,mp.inf]);err=abs(closed-quad)/max(1,abs(closed))
assert err<mp.mpf('1e-30')
result={'transported_regulator':'lambda^(-2eta) nu^eta |a+chi-Z-U|^(-eta), a=h/lambda²','source31_V_integral':str(i31),'source23_symmetric_Feynman_V_boundary':str(half),'source23_large_symmetric_cut':str(Vcut(mp.mpf('1e12'))),'source23_arc_retained':True,'source23_boundary_scope':'symmetric Feynman distribution extension; full inherited infinity overlap not evaluated','finite_a':str(ashift),'conditional_actual_source12_plus23_integral':str(closed),'independent_Fourier_parameter_quadrature':str(quad),'relative_error':str(err),'source12_status':'unambiguous proper V integral','source31_status':'both V poles upper and 1/V²; vanishes','full_p_chart_status':'not claimed complete; marginal source23 infinity assignment and large-a transverse matching remain explicit'}
(OUT/'p_transported_support_checks.json').write_text(json.dumps(result,indent=2)+'\n')
for key,value in result.items():print(key,':',value,flush=True)
