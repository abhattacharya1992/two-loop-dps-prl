#!/usr/bin/env python3
"""New open scalar diagnostic. Builds tensor contractions from source rules;
reads no archived pickle or serialized output. All denominators retain delta.
"""
from pathlib import Path
import importlib.util, sys, time, json
import sympy as s
from itertools import product
from functools import lru_cache
base=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('input_tensor_rules',base/'regenerated/source/exact_scalar.py')
a=importlib.util.module_from_spec(spec);spec.loader.exec_module(a)
u,v,x,z,delta,d=a.u,a.v,a.x,a.z,a.delta,a.d
h,t=s.symbols('h t',real=True)
gK,eg,fg=s.symbols('gK eg fg', real=True)
a.G[(2,7)]=gK;a.G[(5,7)]=eg;a.G[(6,7)]=fg;a.dot.cache_clear()
P,R,K,e,f,g=a.P,a.R,a.K,a.e,a.f,a.U
add,scale,dot,V,T,sew,prod=a.add,a.scale,a.dot,a.V,a.T,a.sew,a.tensor_product
p=add(scale(x-z,P),scale(t*(x-z)/x,K),scale(u,R))
q=add(scale(z,P),scale(t*z/x,K),scale(v-u,R))
k=add(scale(1-x,P),scale(-t,K),scale(-v,R))
r=scale(h,R)
ks=[p,q,k];labs=['i','j','k'];pairs=[(0,1,2),(1,2,0),(2,0,1)]
source=[]
for I,J,H in pairs:
 qij=add(ks[I],ks[J])
 source.append((prod(V(P,scale(-1,qij),scale(-1,ks[H]),'a','l',labs[H]),V(qij,scale(-1,ks[I]),scale(-1,ks[J]),'l',labs[I],labs[J])),dot(qij,qij)+s.I*delta))
source.append(([(s.Rational(3,2),(('a','j'),('i','k')),()),(-s.Rational(3,2),(('a','i'),('j','k')),())],s.Integer(1)))
weights=[1,-s.Rational(1,2),-s.Rational(1,2),1]
hard=[(V(p,q,r,'i','j','b'),s.Integer(1))]
hks=[p,q,r];hls=['i','j','b']
for I,J,H in pairs:
 qij=add(hks[I],hks[J]);den=dot(qij,qij)+s.I*delta
 hard.append((prod(V(hks[I],hks[J],scale(-1,qij),hls[I],hls[J],'s'),T(qij,hks[H],'s',hls[H])),den))
# pi_n(k) contracted with F3, exactly, not transverse-only approximation.
B3=[(1,(),(('k',g),)),(t*gK/(1-x),(),(('k',R),))]
pol=[(1,(),(('a',e),('b',f)))]
def gp(i,j):return [(1,((i,j),),()),(-1,(),((i,P),(j,R))),(-1,(),((i,R),(j,P)))]
Krule=[]
for c,gs,vs in gp('w','j'):Krule.append((c/(x-z),gs,vs+(('i',R),)))
for c,gs,vs in gp('w','i'):Krule.append((-c/z,gs,vs+(('j',R),)))
Krule.append((t*(x-2*z)/((x-z)*z*x),(),(('w',K),('i',R),('j',R))))
JW=prod(Krule,[(-x*h,(('w','b'),),())])
Ds=[dot(ki,ki)+s.I*delta for ki in ks]
@lru_cache(None)
def jet(expr):
 return (expr.subs(t,0) if hasattr(expr,'subs') else expr, s.diff(expr,t).subs(t,0))
def first_degree(terms):
 factors=[];edges=[];atts=[]
 for c,gs,vs in terms:factors.append(s.sympify(c));edges.extend(gs);atts.extend(vs)
 parent={}
 def root(a):
  parent.setdefault(a,a)
  if parent[a]!=a:parent[a]=root(parent[a])
  return parent[a]
 def union(a,b):parent[root(a)]=root(b)
 for i,j in edges:union(i,j)
 for i,_ in atts:root(i)
 comp={root(i):[] for i in parent}
 for i,vec in atts:comp[root(i)].append(vec)
 for vecs in comp.values():
  if not vecs:factors.append(d)
  elif len(vecs)==2:factors.append(dot(*vecs))
  else:raise ValueError(vecs)
 f0=s.Integer(1);f1=s.Integer(0)
 for fac in factors:
  c0,c1=jet(fac);f0,f1=f0*c0,f1*c0+f0*c1
 return f1
records=[];start=time.time()
for si,(S,sd) in enumerate(source):
 for hi,(H,hd) in enumerate(hard+[(JW,s.Integer(1))]):
  print('starting',si,hi,flush=True)
  N1=weights[si]*s.Add(*(first_degree(terms) for terms in product(S,H,B3,pol)))
  N1=s.factor(s.expand(N1))
  print('numerator ready',si,hi,flush=True)
  den=sd*hd*s.prod(Ds)
  nn=N1
  den=den.subs(t,1)
  record={'source':si,'hard':hi,'numerator_1':str(nn),'denominator':str(den)}
  if hi!=1:
   up=s.Poly(nn,u)
   fps=[s.Poly(fac.subs(t,1),u) for fac in [sd,hd]+Ds]
   dd=sum(fp.degree() for fp in fps);lead=s.prod(fp.LC() for fp in fps)
   b1=sum(fp.nth(fp.degree()-1)/fp.LC() for fp in fps if fp.degree()>0)
   if up.degree()>dd: raise AssertionError((si,hi,up.degree(),dd))
   c0=up.nth(dd)/lead;cm1=up.nth(dd-1)/lead-c0*b1
   record['C0']=str(s.factor(c0));record['Cm1']=str(s.factor(cm1))
  records.append(record)
  print('term',si,hi,'elapsed',time.time()-start,flush=True)
(base/'diagnostic/open_terms.json').write_text(json.dumps(records,indent=2))
# Sum first-degree C0/Cm1 for remainder J-J12-JW.
for field in ['C0','Cm1']:
 expr=sum((-1 if r['hard']==4 else 1)*s.sympify(r[field],locals={str(q):q for q in [u,v,x,z,delta,d,h,t,gK,eg,fg,a.K2,a.eK,a.fK,a.ef]}|{'I':s.I}) for r in records if r['hard']!=1)
 res=s.factor(expr)
 print(field,'=',res,flush=True)
 (base/f'diagnostic/{field}.txt').write_text(str(res)+'\n')
