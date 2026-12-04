#!/usr/bin/env python3
"""Fresh actual PS source-23/hard23 numerator with symbolic U,Z,chi,h,y.

Keep v unscaled, but z=lambda^2 Z,u=lambda^2 U,x=h+lambda^2 chi,
and all transverse vectors=lambda times the displayed generic rational vectors.
Physical epsilon is four dimensional. No archived result is read.
"""
from pathlib import Path
from itertools import product
from functools import lru_cache
import json,time,argparse
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
ROOT=Path(__file__).resolve().parents[1]
(ROOT/'results').mkdir(parents=True,exist_ok=True)
rr,la,v,UU,ZZ,XX,hh,yy,Kx,Ky,Kh,Lx,Ly,Lh,Qx,Qy,Qh=ring('la,v,U,Z,chi,h,y,Kx,Ky,Kh,Lx,Ly,Lh,Qx,Qy,Qh',QQ)
zero=rr.zero
cv=lambda x: x if hasattr(x,'ring') else rr.from_expr(s.sympify(x))
R=s.Rational
DATA={'h':hh,'y':yy,'chi':XX,'Z':ZZ,'U':UU,
 'K':[Kx,Ky,Kh],'L':[Lx,Ly,Lh],
 'q':[Qx,Qy,Qh],'e':[R(1),R(2)],'f':[R(3),-R(1)]}
@lru_cache(None)
def eps(a,b,c,d):
 seq=(a,b,c,d)
 return 0 if max(seq)>3 or len(set(seq))<4 else (-1)**sum(seq[i]>seq[j] for i in range(4) for j in range(i+1,4))
def trunc(p):return rr.from_dict({mon:c for mon,c in p.items() if mon[0]<=2})
def calc(N=5,source=23):
 sg=[1]+[-1]*(N-1);g=lambda a,b:sg[a] if a==b else 0
 vec=lambda *a:[cv(t) for t in a]+[zero]*(N-len(a))
 P=vec(1,0,0,1);Rr=vec(R(1,2),0,0,-R(1,2))
 e=vec(0,*DATA['e'],0);f=vec(0,*DATA['f'],0)
 def trans(key):
  a=DATA[key];return vec(0,la*cv(a[0]),la*cv(a[1]),0,la*cv(a[2]))
 K,L,q=map(trans,('K','L','q'))
 add=lambda *aa:[sum((a[i] for a in aa),zero) for i in range(N)]
 mul=lambda c,a:[cv(c)*b for b in a]
 neg=lambda a:mul(-1,a)
 dot=lambda a,b:sum((sg[i]*a[i]*b[i] for i in range(N)),zero)
 h,y,chi,Z,U=[cv(DATA[k]) for k in ('h','y','chi','Z','U')]
 x=h+la**2*chi;z=la**2*Z;u=la**2*U
 p=add(mul(x-z,P),K,neg(L),mul(u,Rr))
 ell=add(mul(z,P),L,mul(v-u,Rr))
 k=add(mul(1-x,P),neg(K),mul(-v,Rr))
 m=add(mul(h-x,P),q,neg(K),mul(y-v,Rr))
 n=add(mul(x-h,P),K,neg(q),mul(1-y+v,Rr))
 Q23=add(ell,k);H23=add(ell,m);H31=add(m,p)
 def V(a,b,c,i,j,t):return g(i,j)*(a[t]-b[t])+g(j,t)*(b[i]-c[i])+g(t,i)*(c[j]-a[j])
 def E(a,b,i,j):return sum((eps(i,j,c,d)*sg[c]*sg[d]*a[c]*b[d] for c in range(4) for d in range(4)),zero)
 def U3(a,b,c,i,j,t):return sum((eps(i,j,t,d)*sg[d]*(a[d]+b[d]+c[d]) for d in range(4)),zero)
 S={}
 ks=[p,ell,k]
 pairmap={12:(0,1,2),23:(1,2,0),31:(2,0,1)}
 if source==4:
  for mu,nu,ro in product(range(N),repeat=3):
   val=cv(R(3,2))*(e[nu]*g(mu,ro)-e[mu]*g(nu,ro))
   if val:S[mu,nu,ro]=val
 else:
  I,J,H=pairmap[source];pair=add(ks[I],ks[J]);weight=cv(1 if source==12 else -R(1,2))
  for inds in product(range(N),repeat=3):
   val=sum((sg[t]*sg[al]*e[al]*V(P,neg(pair),neg(ks[H]),al,t,inds[H])*V(pair,neg(ks[I]),neg(ks[J]),t,inds[I],inds[J]) for al in (1,2) for t in range(N)),zero)
   if val:S[inds]=trunc(weight*val)
 O={}
 for ro,be in product(range(N),repeat=2):
  val=sum((sg[ga]*sg[al]*f[al]*E(k,n,ro,ga)*V(Rr,neg(m),neg(n),al,be,ga) for al in (1,2) for ga in range(N)),zero)
  if val:O[ro,be]=trunc(val)
 def contract(H):
  val=zero
  for (mu,nu,ro),ss in S.items():
   for be in range(N):
    hh=H.get((mu,nu,be),zero);oo=O.get((ro,be),zero)
    if hh and oo:val+=trunc(sg[mu]*sg[nu]*sg[ro]*sg[be]*ss*hh*oo)
  return val
 nums={}
 hard={name:{} for name in ('H0','H23','H31')}
 for mu,nu,be in product(range(N),repeat=3):
  vals={
   'H0':U3(p,ell,m,mu,nu,be),
   'H23':-sum((sg[t]*V(ell,m,neg(H23),nu,be,t)*E(H23,p,t,mu) for t in range(N)),zero),
   'H31':-sum((sg[t]*V(m,p,neg(H31),be,mu,t)*E(H31,ell,t,nu) for t in range(N)),zero)}
  for name,val in vals.items():
   if val:hard[name][mu,nu,be]=val
 for name,H in hard.items():
  if name=='H23':nums[name]=contract({k:trunc(val) for k,val in H.items()})
 den={name:dot(a,a) for name,a in [('p',p),('ell',ell),('k',k),('m',m),('n',n),('S12',add(p,ell)),('S23',Q23),('S31',add(k,p)),('H23',H23),('H31',H31)]}
 n=nums['H23']
 # Extract lambda^2 directly in the exact sparse polynomial ring.
 n2=rr.from_dict({(0,*mon[1:]):c for mon,c in n.items() if mon[0]==2}).as_expr()
 # Keep an exact polynomial representation; avoid multivariate factorisation
 # of the large generic-probe numerator. Downstream comparisons expand it.
 return {'dimension':N,'source':source,'numerator_lambda2':str(n2),
  'coordinate_coefficients':{str(z):str(s.factor_terms(s.diff(n2,s.Symbol(z)))) for z in ('U','Z','chi')},
  'constant_term':str(n2.subs({s.Symbol('U'):0,s.Symbol('Z'):0,s.Symbol('chi'):0})),
  'linearity_check':str(s.expand(n2-sum(s.Symbol(z)*s.diff(n2,s.Symbol(z)) for z in ('U','Z','chi'))-n2.subs({s.Symbol('U'):0,s.Symbol('Z'):0,s.Symbol('chi'):0}))),
  'data':{k:str(z) for k,z in DATA.items()},'truncation':'Exact numerator polynomial truncation at lambda^2 after tensor products; no propagator expansion or archived output.'}
def main():
 for ei,fi in ((1,1),(1,2)):
  DATA['e']=[R(ei==1),R(ei==2)];DATA['f']=[R(fi==1),R(fi==2)]
  tic=time.time();out=calc(5,23)
  (ROOT/'results'/f'tail_tensor_component_{ei}{fi}.json').write_text(json.dumps(out,indent=2)+'\n')
  print('component',ei,fi,'coordinate lengths',{k:len(z) for k,z in out['coordinate_coefficients'].items()},'transverse length',len(out['constant_term']),'elapsed',time.time()-tic,flush=True)
if __name__=='__main__':main()
