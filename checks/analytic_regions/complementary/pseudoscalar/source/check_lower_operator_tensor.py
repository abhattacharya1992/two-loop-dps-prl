#!/usr/bin/env python3
"""Direct two-parton tensor/color precursor of the nested transverse overlap.
No division by a Born tensor or importing a scalar cancellation.
"""
import derive_endpoint_fast as eng
from derive_endpoint_fast import *
eng.DEPTH=2
q12=add(k1,k2)
split=V(P,scale(-1,q12),scale(-1,k3),'a','i','k')
ht=epstensor(q12,m,'i','b','eo')
coeff=eng.fastcoeffs(split,ht,s.Integer(1))
rr=pickle.load(open(OUT/'leading_hard23_fresh.pkl','rb'))
F=s.factor(rr[0]['N'][2]/(16*xh*y))
for j,c in coeff.items():print('direct two-parton numerator lambda^',j,'=',c,flush=True)
N2=coeff.get(2,0)
assert s.factor(N2+4*F)==0
def Gp(a,b):return [(1,((a,b),),()),(-1,(),((a,P),(b,R))),(-1,(),((a,R),(b,P)))]
pinparts=[(Gp('w','i'),s.Integer(1)),([(-1,(),(('w',K),('i',R)))],xh)]
pbarparts=[(Gp('t','b'),s.Integer(1)),([(-1,(),(('t',sub(Q,K)),('b',P)))],y)]
cc=epstensor(scale(x,P),scale(y-v,R),'w','t','ec')
NO=s.Integer(0)
for pi,di in pinparts:
 for pb,dbb in pbarparts:
  hh=tprod(tprod(lift(pi),cc),lift(pb))
  qq=eng.fastcoeffs(split,hh,s.Integer(1))
  assert qq.get(0,0)==0
  NO+=qq.get(2,0)/(di*dbb)
NO=s.factor(NO)
print('first ordinary operator direct N2=',NO,flush=True)
print('first ordinary operator N2 +4F=',s.factor(NO+4*F),flush=True)

assert s.factor(NO+4*F)==0
with open(OUT/'lower_operator_tensor_fresh.pkl','wb') as fh:pickle.dump({'full_E_coefficients':coeff,'F_generic':F,'operator_N2':NO,'full_E_residual':s.factor(N2+4*F),'operator_residual':s.factor(NO+4*F)},fh)
with open(OUT/'lower_operator_tensor_fresh.txt','w') as fh:fh.write('full_E_N2='+str(N2)+'\noperator_N2='+str(NO)+'\nF='+str(F)+'\nfull_E_N2_plus4F=0\noperator_N2_plus4F=0\n')
