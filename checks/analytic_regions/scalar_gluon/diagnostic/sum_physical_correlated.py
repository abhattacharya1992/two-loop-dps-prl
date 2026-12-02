#!/usr/bin/env python3
from pathlib import Path
import sys,pickle,json,time
import sympy as s
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'regenerated/source'));import exact_scalar as a
u,v,x,z,xh,y,delta,d=a.u,a.v,a.x,a.z,a.xh,a.y,a.delta,a.d
w=s.Symbol('w',real=True)
Dl=-a.L2-2*z*(w-z)+s.I*delta
Ds=-a.L2+2*(1-z)*(w-z)+s.I*delta
Dh=-a.Q2-a.L2+2*a.LQ+2*(xh-z)*(w-z+y)+s.I*delta
with open(root/'diagnostic/physical_correlated.pkl','rb') as f:data=pickle.load(f)
tic=time.time();terms=[]
DL,DS,DH=s.symbols('DL DS DH')
repl={s.expand(Dl):DL,s.expand(Ds):DS,s.expand(Dh):DH,s.expand(-Dh):-DH}
for r in data:
 if r['Cm1']==0:continue
 rr=s.cancel(r['Cm1'].xreplace(repl)*DL*DS*DH)
 print(r['source'],r['hard'],'canceled',len(str(rr)),round(time.time()-tic,1),flush=True)
 terms.append((-1 if r['hard']=='Wilson_leading' else 1)*rr)
dr=16*x*(x-1)*(x-xh)**2*(x-z)*(x-z-1)
nr=s.Add(*(s.cancel(term*dr) for term in terms))
nr=s.expand(nr.subs({DL:Dl,DS:Ds,DH:Dh}))
print('collected common numerator',round(time.time()-tic,1),flush=True)
ps=s.Poly(nr,a.eL,a.eQ,a.ef,a.fK,a.fL,a.fQ)
cs={}
for mon,co in ps.terms():
 if mon==(0,0,1,0,0,0):
  vlist=[w,y,a.L2,a.LQ,a.Q2,delta];pc=s.Poly(co,*vlist)
  cs[mon]=s.Add(*(s.factor(cc)*s.prod(vv**kk for vv,kk in zip(vlist,mm)) for mm,cc in pc.terms()))
 else:cs[mon]=s.factor(co)
 print('tensor coefficient',mon,'done',round(time.time()-tic,1),flush=True)
res=s.Add(*(co*s.prod(b**q for b,q in zip([a.eL,a.eQ,a.ef,a.fK,a.fL,a.fQ],mon)) for mon,co in cs.items()))/dr
print('denominator=',dr,flush=True)
for mon,co in cs.items():print(mon,co,flush=True)
(root/'diagnostic/physical_Cm1_common_numerator.txt').write_text(str(res)+'\n')
with open(root/'diagnostic/physical_Cm1_compact.pkl','wb') as f:pickle.dump({'numerator':res,'Dl':Dl,'Ds':Ds,'Dh':Dh,'variable':w,'tensor_coefficients':cs,'fraction_denominator':dr},f)
(root/'diagnostic/physical_Cm1.txt').write_text(str(res/(Dl*Ds*Dh))+'\n')
