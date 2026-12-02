#!/usr/bin/env python3
"""Full d-dimensional metric algebra with physical-four-dimensional Levi-Civita.
Two epsilon tensors reduce to barred Gram determinants. Full and barred
transverse invariants remain independent until any chosen projection.
"""
import sys,pickle,time
from pathlib import Path
from itertools import product,permutations
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).parent))
from tensor_base import *
barK2,barL2,barQ2,barKL,barKQ,barLQ=s.symbols('barK2 barL2 barQ2 barKL barKQ barLQ',real=True)
bareK,bareL,bareQ,barfK,barfL,barfQ,baref=s.symbols('bareK bareL bareQ barfK barfL barfQ baref',real=True)
barreplace=dict(zip((K2,L2,Q2,KL,KQ,LQ,eK,eL,eQ,fK,fL,fQ,ef),(barK2,barL2,barQ2,barKL,barKQ,barLQ,bareK,bareL,bareQ,barfK,barfL,barfQ,baref)))
@lru_cache(None)
def bardot(a,b):return dot(a,b).xreplace(barreplace)
lift=lambda ts:[(c,g,v,()) for c,g,v in ts]
def epstensor(p,q,a,b,prefix):
    # E^{ab}(p,q)=epsilon^{abrs} p_r q_s.
    return [(1,(),((prefix+'1',p),(prefix+'2',q)),((a,b,prefix+'1',prefix+'2'),))]
def U3(p,q,r,a,b,c,prefix):return [(1,(),((prefix,add(p,q,r)),),((a,b,c,prefix),))]
def tprod(A,B):return [(ca*cb,ga+gb,va+vb,ea+eb) for ca,ga,va,ea in A for cb,gb,vb,eb in B]
def parity(seq):return (-1)**sum(seq[i]>seq[j] for i in range(len(seq)) for j in range(i+1,len(seq)))
@lru_cache(None)
def gram_det(rows,cols):
    n=len(rows)
    return s.Add(*(parity(p)*s.prod(bardot(rows[i],cols[p[i]]) for i in range(n)) for p in permutations(range(n))))

def contract_eps(terms):
    coefficient=1;edges=[];vecs=[];epsilon=[]
    for c,gs,vs,es in terms:coefficient*=c;edges+=list(gs);vecs+=list(vs);epsilon+=list(es)
    if len(epsilon)!=2:raise ValueError('exactly two eps required')
    parent={}
    def root(a):
      parent.setdefault(a,a)
      if parent[a]!=a:parent[a]=root(parent[a])
      return parent[a]
    def union(a,b):parent[root(a)]=root(b)
    for a,b in edges:union(a,b)
    for a,_ in vecs:root(a)
    for ep in epsilon:
      for a in ep:root(a)
    comp={root(a):[] for a in parent}
    for a,vv in vecs:comp[root(a)].append(('v',vv))
    for ei,ep in enumerate(epsilon):
      for si,a in enumerate(ep):comp[root(a)].append(('e',ei,si))
    cross=[];attached=[{},{}]
    for endpoints in comp.values():
      if not endpoints:coefficient*=d;continue
      if len(endpoints)!=2:raise ValueError(('not pair',endpoints))
      a,b=endpoints
      if a[0]=='v' and b[0]=='v':coefficient*=dot(a[1],b[1])
      elif a[0]=='e' and b[0]=='e':
        if a[1]==b[1]:return s.Integer(0)
        if a[1]==1:a,b=b,a
        cross.append((a[2],b[2]))
      else:
        if a[0]=='v':a,b=b,a
        attached[a[1]][a[2]]=b[1]
    cross.sort();c1=[a for a,b in cross];c2=[b for a,b in cross]
    f1=sorted(attached[0]);f2=sorted(attached[1])
    assert len(cross)+len(f1)==4 and len(cross)+len(f2)==4
    sg=parity(c1+f1)*parity(c2+f2)
    determinant=gram_det(tuple(attached[0][a] for a in f1),tuple(attached[1][b] for b in f2))
    return -sg*s.factorial(len(cross))*coefficient*determinant

def sew_eps(*ts):return s.Add(*(contract_eps(tt) for tt in product(*ts)))

hard_A=[(U3(k1,k2,m,'i','j','b','ea0'),s.Integer(1))]
hks=[k1,k2,m];hls=['i','j','b']
for I,J,H in pairs:
    q=add(hks[I],hks[J]);den=dot(q,q)+s.I*delta
    h=tprod(lift(V(hks[I],hks[J],scale(-1,q),hls[I],hls[J],'h')),epstensor(q,hks[H],'h',hls[H],'ea'))
    hard_A.append(([(-c,g,vs,es) for c,g,vs,es in h],den))
hard2_A=epstensor(k3,n,'k','c','eb')
