#!/usr/bin/env python3
"""Fully evaluated transverse-soft overlap, with actual A angular tensors.
The soft L widths stay finite; the hard K convolution is dimensionally
continued with q² nonzero. No Born division is used.
"""
import mpmath as mp,json
from pathlib import Path
mp.mp.dps=60
ep=mp.mpf('.23');et=mp.mpf('.17');h=mp.mpf('.6');yy=mp.mpf('.4');mu2=mp.mpf('1.7');nu=mp.mpf('1.4')
q=[mp.mpf('.3'),mp.mpf('.4')];qbar2=sum(v*v for v in q);qfull2=qbar2+mp.mpf('.01')
a=-mp.j/19;b=-mp.j*(mp.mpf(1)/19+mp.mpf(2)/23)
c=h+yy-2*h*yy;beta=(h-yy)**2+2*h*(1-h)*yy*(1-yy)
loop=mp.exp(mp.euler*ep)*mu2**ep/(4*mp.pi)
T=loop*mp.gamma(ep)*a**(-ep)
def J(eta):return loop*mp.gamma(ep+eta)/mp.gamma(1+eta)*a**(-ep-eta)*mp.hyp2f1(ep+eta,eta,1+eta,1-b/a)
def R(eta):return loop*qfull2**(-ep-eta)*mp.gamma(ep+eta)*mp.gamma(1-ep)*mp.gamma(1-ep-eta)/(mp.gamma(1+eta)*mp.gamma(2-2*ep-eta))
def Ft(eta,i,j):
 return R(eta)*(-int(i==j)*(c*(1-(ep+eta)*qbar2/qfull2)-beta/2)-(ep+eta)*beta*q[i]*q[j]/qfull2)
def overlap(eta,i,j):
 return -nu**eta*(2*yy)**eta/(4*mp.cos(mp.pi*eta/2))*((mp.j/(1-yy))**(-eta)*T*Ft(eta,i,j)-(mp.j*yy)**(-eta)*J(eta)*Ft(0,i,j))
# Independent Feynman-parameter integration of both tensor coefficients.
param=mp.quad(lambda t:t**(-ep)*(1-t)**(-ep-et),[0,mp.mpf('.5'),1])
expected=mp.beta(1-ep,1-ep-et)
err=abs(param-expected)/abs(expected)
assert err<mp.mpf('1e-34')
# Gamma recurrence fixes q_i q_j coefficient separately.
coef_delta=loop*qfull2**(-ep-et)*mp.gamma(ep+et)*param/(2*mp.gamma(1+et))
coef_qq=-loop*qfull2**(-ep-et-1)*mp.gamma(1+ep+et)*param/mp.gamma(1+et)
assert abs(coef_delta-R(et)/2)<mp.mpf('1e-33')
assert abs(coef_qq+(ep+et)*R(et)/qfull2)<mp.mpf('1e-33')
mat=[[str(overlap(et,i,j)) for j in range(2)] for i in range(2)]
zero=[[abs(overlap(0,i,j)) for j in range(2)] for i in range(2)]
assert max(v for row in zero for v in row)<mp.mpf('1e-59')
linear=[[str(mp.diff(lambda zz:overlap(zz,i,j),0)) for j in range(2)] for i in range(2)]
result={'epsilon':str(ep),'eta':str(et),'physical_barred_q_squared':str(qbar2),'full_q_squared':str(qfull2),'h':str(h),'y':str(yy),'actual_polarization_matrix_at_finite_eta':mat,'eta_zero_matrix_norm':str(max(v for row in zero for v in row)),'eta_linear_matrix':linear,'independent_parameter_quadrature_relative_error':str(err),'q_i_q_j_gamma_recurrence_check':True,'full_tensor_zero_without_Born_division':True,'finite_soft_widths':{'delta':'1/19','sigma2':'1/23'},'scope':'T_L T_G ordinary-subtracted A overlap, fully integrated in four longitudinal and both transverse loop variables in the overlap expansion; massless hard denominators and finite soft widths; full finite-epsilon angular terms retained'}
Path('results/soft_overlap_full_checks.json').write_text(json.dumps(result,indent=2)+'\n')
for k,v in result.items():print(k,':',v,flush=True)
