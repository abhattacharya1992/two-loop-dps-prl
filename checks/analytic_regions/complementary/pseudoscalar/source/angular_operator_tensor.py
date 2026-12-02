#!/usr/bin/env python3
"""Integrate the actual lower-operator tensor, retaining physical trace2 vs D.
The full generic barred/external tensor is retained before specialization.
"""
from derive_endpoint import *
eps0,RR,BBub=s.symbols('eps RR BBub')
rr=pickle.load(open(OUT/'leading_hard23_fresh.pkl','rb'))
F=s.expand(rr[0]['N'][2]/(16*xh*y))
varsK=(barK2,barKQ,bareK,barfK,eK,fK)
mm={barK2:RR*(1-eps0*barQ2/Q2)+barQ2*BBub/2,barKQ:barQ2*BBub/2,
 bareK:bareQ*BBub/2,barfK:barfQ*BBub/2,eK:eQ*BBub/2,fK:fQ*BBub/2,
 bareK*barfK:RR*(-baref/2-eps0*bareQ*barfQ/Q2)+bareQ*barfQ*BBub/2,
 bareK*fK:RR*(-baref/2-eps0*bareQ*fQ/Q2)+bareQ*fQ*BBub/2,
 eK*barfK:RR*(-baref/2-eps0*eQ*barfQ/Q2)+eQ*barfQ*BBub/2,
 eK*fK:RR*(-ef/2-eps0*eQ*fQ/Q2)+eQ*fQ*BBub/2}
ans=0
for powers,cc in s.Poly(F,*varsK).terms():
 mon=s.prod(vv**po for vv,po in zip(varsK,powers))
 assert mon in mm,(mon,cc)
 ans+=cc*mm[mon]
ans=s.factor(ans)
assert not ans.has(BBub)
ss={bareQ:eQ,barfQ:fQ,baref:ef}
c=xh+y-2*xh*y;b=(xh-y)**2+2*xh*(1-xh)*y*(1-y)
expected=RR*(ef*(c*(1-eps0*barQ2/Q2)-b/2)-eps0*b*eQ*fQ/Q2)
assert s.factor(ans.xreplace(ss)-expected)==0
print('generic integrated tensor / RR:',s.factor(ans/RR),flush=True)
print('physical-external identity residual:',s.factor(ans.xreplace(ss)-expected),flush=True)
print('physical eps poles retain finite anisotropic tensor -b (e.q)(f.q)/(4pi q²)',flush=True)
with open(OUT/'angular_operator_tensor.json','w') as fh:
 json.dump({'generic_tensor':str(ans),'physical_external_tensor':str(expected),'scalar_bubble_cancels':True,'bar_trace':2,'full_transverse_dimension':'2-2epsilon','R_epsilon':'exp(gamma_E epsilon) Gamma(epsilon) Gamma(1-epsilon)^2/(4pi Gamma(2-2epsilon)) (mu²/q²)^epsilon','finite_anisotropic_tensor':'-b (e.q)(f.q)/(4pi q²)','finite_barred_trace_tensor':'-c (e.f) barq²/(4pi q²)'},fh,indent=2);fh.write('\n')
