#!/usr/bin/env python3
"""Fresh actual PS source-23 numerator polynomials before the v integration.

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
rr,la,v=ring('la,v',QQ)
zero=rr.zero
cv=lambda x: x if hasattr(x,'ring') else rr.from_expr(s.sympify(x))
R=s.Rational
DATA={'h':R(3,5),'y':R(2,5),'chi':R(2,7),'Z':R(3,8),'U':R(7,13),
 'K':[R(1,3),R(1,4),R(1,11)],'L':[R(1,7),-R(1,5),-R(1,13)],
 'q':[R(1,6),R(1,8),R(2,17)],'e':[R(1),R(2)],'f':[R(3),-R(1)]}
@lru_cache(None)
def eps(a,b,c,d):
 seq=(a,b,c,d)
 return 0 if max(seq)>3 or len(set(seq))<4 else (-1)**sum(seq[i]>seq[j] for i in range(4) for j in range(i+1,4))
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
   if val:S[inds]=weight*val
 O={}
 for ro,be in product(range(N),repeat=2):
  val=sum((sg[ga]*sg[al]*f[al]*E(k,n,ro,ga)*V(Rr,neg(m),neg(n),al,be,ga) for al in (1,2) for ga in range(N)),zero)
  if val:O[ro,be]=val
 def contract(H):
  val=zero
  for (mu,nu,ro),ss in S.items():
   for be in range(N):
    hh=H.get((mu,nu,be),zero);oo=O.get((ro,be),zero)
    if hh and oo:val+=sg[mu]*sg[nu]*sg[ro]*sg[be]*ss*hh*oo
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
 for name,H in hard.items():nums[name]=contract(H)
 gp=lambda a,b:g(a,b)-P[a]*Rr[b]-Rr[a]*P[b]
 pp=add(K,neg(L));ep=L;mp=add(q,neg(K))
 for ik in range(4):
  for ip in range(2):
   H={}
   for mu,nu,be in product(range(N),repeat=3):
    vv=zero
    for lam,tau in product((1,2),repeat=2):
     C=E(mul(x,P),mul(y-v,Rr),lam,tau)
     if not C:continue
     parts=(Rr[mu]*gp(lam,nu),-gp(lam,mu)*Rr[nu],Rr[mu]*Rr[nu]*pp[lam],-Rr[mu]*Rr[nu]*ep[lam])
     Pi=gp(tau,be) if ip==0 else -mp[tau]*P[be]
     vv+=sg[lam]*sg[tau]*C*parts[ik]*Pi
    if vv:H[mu,nu,be]=vv
   nums[f'W{ik+1}P{ip}']=contract(H)
 den={name:dot(a,a) for name,a in [('p',p),('ell',ell),('k',k),('m',m),('n',n),('S12',add(p,ell)),('S23',Q23),('S31',add(k,p)),('H23',H23),('H31',H31)]}
 return {'dimension':N,'source':source,'data':{k:str(z) for k,z in DATA.items()},
  'numerators':{name:str(pol.as_expr()) for name,pol in nums.items()},
  'numerator_degrees':{name:{'lambda':pol.degree(la),'v':pol.degree(v)} for name,pol in nums.items()},
  'denominators_without_width':{name:str(pol.as_expr()) for name,pol in den.items()},
  'wilson_denominators':{'Aw':str((x-z).as_expr()),'Bw':str(z.as_expr()),'Xw':str(x.as_expr()),'Yw':str((y-v).as_expr())},
  'numerator_coefficients':{name:{str(i)+','+str(j):str(c) for (i,j),c in pol.items()} for name,pol in nums.items()},
  'notes':['Every quadratic denominator receives the same original +i lambda^2 delta_bar.',
   'Wilson Aw,Bw,Yw receive +i lambda^2 zeta_1,+i lambda^2 zeta_2,+i lambda^2 zeta_m; Xw additive.',
   'Source color -1/2 included. Jrem=H0+H23/DH23+H31/DH31-sum W.',
   'Physical regulator nu^eta |x-z-u|^-eta is independent of v and factors from this exact one-variable integration.']}
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--dimension',type=int,default=5);ap.add_argument('--source',type=int,default=23);args=ap.parse_args()
 t=time.time();out=calc(args.dimension,args.source)
 (ROOT/'results'/f'actual_v_polynomials_s{args.source}_d{args.dimension}.json').write_text(json.dumps(out,indent=2)+'\n')
 for name,degree in out['numerator_degrees'].items():print(name,degree,flush=True)
 print('DONE elapsed',time.time()-t,flush=True)
if __name__=='__main__':main()
