#!/usr/bin/env python3
"""Exact d-dimensional B_n^2 B_bar^1 sewing, two specified coefficients.
Finite Wilson i0 prescriptions are NOT collapsed at endpoints: this file is
only the rational fixed-interior-z expression; ordered endpoint rule is in report.
"""
import sys,pickle,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
from exact_scalar import *
from scalar_laurent_fast import extract

def Gperp(a,b):return [(1,((a,b),),()),(-1,(),((a,P),(b,R))),(-1,(),((a,R),(b,P)))]
def vector_factor(v,a):return [(1,(),((a,v),))]
a=x-z;b=z
Bvec=scale(1/(a*b*x),sub(scale(a,K),scale(x,L)))
Krule=[]
for c,gs,vs in Gperp('wB','j'):Krule.append((c/a,gs,vs+(('i',R),)))
for c,gs,vs in Gperp('wB','i'):Krule.append((-c/b,gs,vs+(('j',R),)))
Krule.append((1,(),(('wB',Bvec),('i',R),('j',R))))
mperp=sub(Q,K)
Pibar=Gperp('tB','b')+[(-1/(y-v),(),(('tB',mperp),('b',P)))]
q12=add(k1,k2)
coefficients={'leading':[(x*(y-v),(('wB','tB'),),())], 'exact_projection':T(q12,m,'wB','tB')}
if __name__=='__main__':
    tic=time.time()
    for name,C in coefficients.items():
      J=tensor_product(tensor_product(Krule,C),Pibar)
      # hard two-field vertex i C_H times B2=i g f K -> -C_H g f C K.
      J=[(-c,gs,vs) for c,gs,vs in J]
      records=[];laurent=[]
      for si,(S,sd) in enumerate(source):
        numerator=weights[si]*sew(S,J,hard2,opposite,pol)
        rr={'source':si,'hard':f'Wilson_{name}','numerator':numerator,'denominator':external_den*sd,'source_den':sd,'hard_den':s.Integer(1)}
        records.append(rr);ll=extract(rr);laurent.append(ll)
        print(name,si,ll['ndegree'],ll['ddegree'],'elapsed',round(time.time()-tic,2),flush=True)
      with open(OUT/f'wilson_{name}.pkl','wb') as fh:pickle.dump({'data':records,'laurent':laurent,'definition':'J_W=-C_{w t} K^{w i j} Pi_bar^{t b}; fixed interior z'},fh)
    print('DONE',flush=True)
