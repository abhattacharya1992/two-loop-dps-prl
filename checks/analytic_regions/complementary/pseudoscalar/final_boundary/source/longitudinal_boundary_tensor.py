#!/usr/bin/env python3
"""Generic h,y,v tensor coefficient of the actual source23 H0+H31 boundary.
All nonzero hard/current ports in this longitudinal limit are physical.
Consequently the result has no unanchored d-dimensional metric trace.
"""
from itertools import product
from functools import lru_cache
from pathlib import Path
import sympy as s
import json
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
rr,h,y,v=ring('h,y,v',QQ);zero=rr.zero
cv=lambda x:x if hasattr(x,'ring') else rr.from_expr(s.sympify(x))
@lru_cache(None)
def eps(a,b,c,d):
 t=(a,b,c,d)
 return 0 if max(t)>3 or len(set(t))<4 else (-1)**sum(t[i]>t[j] for i in range(4) for j in range(i+1,4))
def coefficient(N,ei,fi):
 sg=[1]+[-1]*(N-1);g=lambda a,b:sg[a] if a==b else 0
 vec=lambda *a:[cv(t) for t in a]+[zero]*(N-len(a))
 P=vec(1,0,0,1);R=vec(s.Rational(1,2),0,0,-s.Rational(1,2))
 add=lambda *aa:[sum((a[i] for a in aa),zero) for i in range(N)]
 mul=lambda c,a:[cv(c)*t for t in a];neg=lambda a:mul(-1,a)
 p=mul(h,P);ell=mul(v,R);k=add(mul(1-h,P),mul(-v,R));m=mul(y-v,R);n=mul(1-y+v,R)
 S=add(ell,k);H=add(m,p)
 def V(a,b,c,i,j,t):return g(i,j)*(a[t]-b[t])+g(j,t)*(b[i]-c[i])+g(t,i)*(c[j]-a[j])
 def E(a,b,i,j):return sum((eps(i,j,c,d)*sg[c]*sg[d]*a[c]*b[d] for c in range(4) for d in range(4)),zero)
 def U(a,b,c,i,j,t):return sum((eps(i,j,t,d)*sg[d]*(a[d]+b[d]+c[d]) for d in range(4)),zero)
 nums={'H0':zero,'H31':zero};hat_ports=0
 for mu,nu,ro,be in product(range(N),repeat=4):
  ss=-cv(s.Rational(1,2))*sum((sg[t]*sg[ei]*V(P,neg(S),neg(p),ei,t,mu)*V(S,neg(ell),neg(k),t,nu,ro) for t in range(N)),zero)
  oo=sum((sg[ga]*sg[fi]*E(k,n,ro,ga)*V(R,neg(m),neg(n),fi,be,ga) for ga in range(N)),zero)
  if not ss or not oo:continue
  hh={'H0':U(p,ell,m,mu,nu,be),'H31':-sum((sg[t]*V(m,p,neg(H),be,mu,t)*E(H,ell,t,nu) for t in range(N)),zero)}
  for name,z in hh.items():
   term=sg[mu]*sg[nu]*sg[ro]*sg[be]*ss*oo*z
   if term:
    nums[name]+=term
    if max(mu,nu,ro,be)>3:hat_ports+=1
 ef=-int(ei==fi)
 n0=cv(ef)*h*(1-h)*(1+h)*v*(1-y+v)*(2-y+v)
 assert nums['H0']==n0,(N,ei,fi,'H0')
 assert nums['H31']==2*h*v*n0,(N,ei,fi,'H31')
 assert hat_ports==0
 return {'N':N,'ei':ei,'fi':fi,'N0':str(n0.as_expr()),'N31':str((2*h*v*n0).as_expr()),'hat_ports_nonzero':hat_ports}
def run():
 checks=[coefficient(N,ei,fi) for N,ei,fi in [(4,1,1),(5,1,1),(6,1,1),(5,1,2),(5,2,2)]]
 return {'checks':checks,'generic_result':'n0=(e.f) h(1-h)(1+h) v(1-y+v)(2-y+v); n31=2hv n0',
  'formal_dimension_argument':'At the displayed longitudinal leading point, both hard tensors have nonzero ports only in the physical four-space, as does the opposite tensor. The source internal contraction is then also physical. No free metric cycle remains; therefore no d-dependent trace is suppressed by specializing the component calculation.',
  'transverse_denominators':'A=|K-L|^2, B=|L|^2, E=|q-K|^2 remain full D-dimensional invariants.',
  'status':'PASS'}
if __name__=='__main__':
 out=run();p=Path(__file__).resolve().parents[1]/'results/generic_longitudinal_tensor.json';p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(out,indent=2)+'\n');print('PASS generic longitudinal tensor and physical-port proof')
