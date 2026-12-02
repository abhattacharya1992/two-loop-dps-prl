#!/usr/bin/env python3
"""Exact numerator-face checks needed for the massless subtracted-chart proof."""
from derive_endpoint import *
rr=pickle.load(open(OUT/'leading_hard23_fresh.pkl','rb'))
nn=[r['N'][2] for r in rr[:3]]
Kzero={vv:0 for vv in [K2,KL,KQ,eK,fK,barK2,barKL,barKQ,bareK,barfK]}
Kq={K2:Q2,KL:LQ,KQ:Q2,eK:eQ,fK:fQ,barK2:barQ2,barKL:barLQ,barKQ:barQ2,bareK:bareQ,barfK:barfQ}
KLface={K2:L2,KL:L2,KQ:LQ,eK:eL,fK:fL,barK2:barL2,barKL:barL2,barKQ:barLQ,bareK:bareL,barfK:barfL}
assert s.factor(nn[0].xreplace(Kzero))==0
assert all(s.factor(n.xreplace(Kq))==0 for n in nn)
assert s.factor(nn[1].xreplace(KLface))==0
rho=s.symbols('rho')
small={a:rho**2*a for a in [K2,L2,KL,barK2,barL2,barKL]}
small.update({a:rho*a for a in [KQ,LQ,eK,eL,fK,fL,barKQ,barLQ,bareK,bareL,barfK,barfL]})
smallq={K2:Q2+2*rho*KQ+rho**2*K2,L2:rho**2*L2,KL:rho*LQ+rho**2*KL,KQ:Q2+rho*KQ,LQ:rho*LQ,eK:eQ+rho*eK,eL:rho*eL,fK:fQ+rho*fK,fL:rho*fL}
for old,new in barreplace.items():
 if old in smallq:smallq[new]=smallq[old].xreplace(barreplace)
def degree_at_zero(n,ss):
 p=s.Poly(s.expand(n.xreplace(ss)),rho)
 return min(j[0] for j,c in p.terms() if c!=0)
a=[degree_at_zero(n,small) for n in nn];b=[degree_at_zero(n,smallq) for n in nn]
assert min(a)>=1 and min(b)>=1
result={'full_barred_invariants_independent':True,'N12_at_K0':0,'all_N_at_Kq':[0,0,0],'N23_at_KL':0,'simultaneous_K_L_soft_numerator_degrees':a,'simultaneous_K_minus_q_L_soft_numerator_degrees':b,'D_surface':'removable combined divided difference','common_domain':'0<Re epsilon<1/4 and |Re eta|<min(Re epsilon/2,(1-4Re epsilon)/4)','remaining_local_distribution_scope':'qT nonzero; distributional extension at transverse boundaries remains separate'}
(OUT/'transverse_face_checks.json').write_text(json.dumps(result,indent=2)+'\n')
for k,v in result.items():print(k,':',v,flush=True)
