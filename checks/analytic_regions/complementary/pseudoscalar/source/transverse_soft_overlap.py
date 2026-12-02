#!/usr/bin/env python3
"""Evaluate the actual nested L-soft overlap after A tensor contractions.
Retain finite Feynman/Wilson widths and separate UV/IR massless pole owners.
"""
from derive_endpoint import *
import mpmath as mp
mp.mp.dps=55
rr=pickle.load(open(OUT/'leading_hard23_fresh.pkl','rb'))
Lzero={a:0 for a in (L2,KL,LQ,eL,fL,barL2,barKL,barLQ,bareL,barfL)}
N12=rr[0]['N'][2];F=s.factor(N12/(16*xh*y))
r23=s.factor(rr[1]['N'][2].xreplace(Lzero)+(1-xh)*N12/(2*xh))
r31=s.factor(rr[2]['N'][2].xreplace(Lzero)-N12/(2*xh))
assert r23==0 and r31==0
# Independent symbolic source sum, with independent Delta0,Delta1.
CC,EE,BB,D0,D1=s.symbols('CC EE BB D0 D1')
source_sum=(1-xh)*N12*D0/CC+xh*(-(1-xh)*N12/(2*xh))*D0/CC+(N12/(2*xh))*(D0-D1)/(-CC/(xh*(1-xh)))
assert s.factor(source_sum-(1-xh)*N12*D1/(2*CC))==0
print('generic full/barred soft numerator identities and Delta0 cancellation: PASS',flush=True)
# Scalar radial integral uses the MSbar measure (e^gamma mu²/(4pi))^eps d^D L/(2pi)^D.
ep=mp.mpf('0.23');et=mp.mpf('0.37');delta0=mp.mpf(1)/19;zet=mp.mpf(1)/23;mu2=mp.mpf('1.7');yy=mp.mpf('0.4');nu=mp.mpf('1.4')
aa=-mp.j*delta0;bb=-mp.j*(delta0+2*zet)
pref=mp.exp(mp.euler*ep)*mu2**ep/(4*mp.pi)
radial=pref/mp.gamma(1-ep)
T=lambda a:pref*mp.gamma(ep)*a**(-ep)
J=lambda a,b,eta:pref*mp.gamma(ep+eta)/mp.gamma(1+eta)*a**(-ep-eta)*mp.hyp2f1(ep+eta,eta,1+eta,1-b/a)
ks=1/(1-ep);kt=1/ep;kj=1/(ep+et)
qt=radial*(mp.quad(lambda t:ks/(t**ks+aa),[0,1])+mp.quad(lambda t:kt/(1+aa*t**kt),[0,1]))
qj=radial*(mp.quad(lambda t:ks/((t**ks+aa)*(t**ks+bb)**et),[0,1])+mp.quad(lambda t:kj/((1+aa*t**kj)*(1+bb*t**kj)**et),[0,1]))
errT=abs(qt-T(aa))/abs(T(aa));errJ=abs(qj-J(aa,bb,et))/abs(J(aa,bb,et))
assert errT<mp.mpf('1e-45') and errJ<mp.mpf('1e-45')
assert abs(J(aa,bb,0)-T(aa))<mp.mpf('1e-50')
# A nonzero hard invariant; this demonstrates the exact overlap before remaining K integration.
Ehard=mp.mpf('0.2')-mp.j*delta0
soft=lambda eta,a=aa,b=bb,E=Ehard:nu**eta*(2*yy)**eta/mp.cos(mp.pi*eta/2)*((mp.j*E/(1-yy))**(-eta)*T(a)-(mp.j*yy)**(-eta)*J(a,b,eta))
small=[{'eta':str(e0),'regulated_overlap_bracket':str(soft(e0)),'divided_by_eta':str(soft(e0)/e0)} for e0 in map(mp.mpf,['.01','.001','.0001'])]
# Massless UV/IR pole split is recorded before summing the scaleless pieces.
M2=mp.mpf('2.3')
UV=lambda eta:(mp.j*Ehard/(1-yy))**(-eta)*M2**(-ep)/ep-(mp.j*yy)**(-eta)*M2**(-ep-eta)/(ep+eta)
IR=lambda eta:-UV(eta)
assert abs(UV(0))<mp.mpf('1e-50')
eta_linear_UV=M2**(-ep)*(1/ep**2+mp.log(yy*(1-yy)*M2/Ehard)/ep)
assert abs(mp.diff(UV,0)-eta_linear_UV)<mp.mpf('1e-49')
# Nonuniform causal boundary at fixed eta; fixed ratio of independent widths.
fixed_eta=mp.mpf('.2');kap=mp.mpf('.6')
causal=[]
for dd in map(mp.mpf,['.001','.0001','.00001','.000001']):
 a=-mp.j*dd;b=-mp.j*(1+2*kap)*dd
 val=soft(fixed_eta,a,b,mp.mpf('.2')-mp.j*dd)
 causal.append({'delta':str(dd),'sigma2_over_delta':str(kap),'fixed_eta_value':str(val),'scaled_delta_eps_eta':str(val*dd**(ep+fixed_eta))})
result={'generic_tensor_checks':{'N23_limit':True,'N31_limit':True,'Delta0_source_sum_cancels':True},'dimension':'D=2-2epsilon','epsilon':str(ep),'eta':str(et),'tadpole_formula':str(T(aa)),'tadpole_radial_quadrature':str(qt),'tadpole_error':str(errT),'two_mass_power_formula':str(J(aa,bb,et)),'two_mass_power_quadrature':str(qj),'two_mass_power_error':str(errJ),'J_eta0_equals_T':True,'eta_small':small,'UV_IR_poles_separated':True,'massless_UV_bracket_eta_linear':str(eta_linear_UV),'massless_IR_bracket_eta_linear':str(-eta_linear_UV),'causal_limit_nonuniformity':causal,'scope':'nested L-soft overlap coefficient evaluated; exact F/(CE) operator tensor remains for K integration; no scaleless-zero assignment'}
(OUT/'transverse_soft_overlap_checks.json').write_text(json.dumps(result,indent=2)+'\n')
for k0,v0 in result.items():print(k0,':',v0,flush=True)
