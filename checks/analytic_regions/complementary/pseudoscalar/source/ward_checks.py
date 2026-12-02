#!/usr/bin/env python3
"""Fresh exact rational PS hard Ward and finite-width ordered B2 checks."""
import sympy as s,json
from itertools import product
from functools import lru_cache
results={}
@lru_cache(None)
def eps(a,b,c,d):
 if len({a,b,c,d})<4 or max(a,b,c,d)>3:return 0
 seq=[a,b,c,d];return (-1)**sum(seq[i]>seq[j] for i in range(4) for j in range(i+1,4))
for N in [4,5]:
 sg=[1]+[-1]*(N-1);g=lambda a,b:sg[a] if a==b else 0
 add=lambda *aa:tuple(sum(a[i] for a in aa) for i in range(N));neg=lambda a:tuple(-t for t in a)
 dot=lambda a,b:sum(sg[i]*a[i]*b[i] for i in range(N))
 def V(p,q,r,a,b,c):return g(a,b)*(p[c]-q[c])+g(b,c)*(q[a]-r[a])+g(c,a)*(r[b]-p[b])
 def E(p,q,a,b):return sum(eps(a,b,i,j)*sg[i]*sg[j]*p[i]*q[j] for i,j in product(range(4),repeat=2))
 def U(p,q,r,a,b,c):return sum(eps(a,b,c,i)*sg[i]*(p[i]+q[i]+r[i]) for i in range(4))
 def Pi(p,a,b):return dot(p,p)*g(a,b)-p[a]*p[b]
 p=tuple(map(s.Rational,['7/5','1/3','-2/7','3/4']+(['1/11'] if N>4 else [])))
 q=tuple(map(s.Rational,['5/6','-2/5','1/7','-1/3']+(['-1/13'] if N>4 else [])))
 r=tuple(map(s.Rational,['9/7','1/6','1/5','-4/9']+(['2/17'] if N>4 else [])))
 delta=s.Rational(1,19)
 def hard(a,b,c):
  ans=U(p,q,r,a,b,c)
  for ka,kb,kc,ia,ib,ic in [(p,q,r,a,b,c),(q,r,p,b,c,a),(r,p,q,c,a,b)]:
   ks=add(ka,kb)
   ans-=sum(V(ka,kb,neg(ks),ia,ib,j)*sg[j]*E(ks,kc,j,ic) for j in range(N))/(dot(ks,ks)+s.I*delta)
  return ans
 residual=[];dropped=[]
 for b,c in product(range(N),repeat=2):
  lhs=sum(sg[a]*p[a]*hard(a,b,c) for a in range(N));pq=add(p,q);rp=add(r,p)
  rhs=sum((Pi(q,b,j)+s.I*delta*g(b,j))*sg[j]*E(pq,r,j,c) for j in range(N))/(dot(pq,pq)+s.I*delta)
  rhs-=sum((Pi(r,c,j)+s.I*delta*g(c,j))*sg[j]*E(rp,q,j,b) for j in range(N))/(dot(rp,rp)+s.I*delta)
  residual.append(s.cancel(lhs-rhs))
  wrong=sum(Pi(q,b,j)*sg[j]*E(pq,r,j,c) for j in range(N))/(dot(pq,pq)+s.I*delta)-sum(Pi(r,c,j)*sg[j]*E(rp,q,j,b) for j in range(N))/(dot(rp,rp)+s.I*delta)
  dropped.append(s.cancel(lhs-wrong))
 assert all(v==0 for v in residual)
 assert any(v!=0 for v in dropped)
 results[f'hard_d{N}']={'components':N*N,'all_residual_zero':True,'dropped_width_fails':sum(v!=0 for v in dropped)}
 print('physical epsilon + full metric d',N,'finite-delta Ward',N*N,'PASS; dropping width fails',sum(v!=0 for v in dropped),'components',flush=True)
a,b,s1,s2,pT,lT=s.symbols('a b s1 s2 pT lT')
A=a+s.I*s1;B=b+s.I*s2;X=A+B
# Test separately the independent gperp and R^nu pperp/lperp coefficients.
actualG=a/A;actualR=-pT/B+a*pT/(B*X)-a*lT/(A*X)
expectedG=1-s.I*s1/A;expectedR=-(pT+lT)/X-s.I*s1*(pT/(B*X)-lT/(A*X))
assert s.simplify(actualG-expectedG)==0 and s.simplify(actualR-expectedR)==0
# Ordered C12−C21/2 exactly reduces to the finite-width K vector part.
ordered=((pT+lT)*(1/B-1/A)/X+(pT-lT)/(A*B))/2
assert s.simplify(ordered-(pT/(B*X)-lT/(A*X)))==0
results['wilson']={'additive_width_identity':True,'finite_damping_Ward_remainder_retained':True}
print('ordered additive-width B2 identity and its nonzero damping Ward remainder PASS',flush=True)
from pathlib import Path
Path('results/ward_checks.json').write_text(json.dumps(results,indent=2)+'\n')
