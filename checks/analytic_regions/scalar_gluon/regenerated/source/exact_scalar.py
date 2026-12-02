#!/usr/bin/env python3
"""Independent covariant d-dimensional scalar endpoint contraction.
No QCD transverse approximation or on-shell replacement is made.
Tensor contraction uses metric graphs: every closed graph gives d.
"""
import sympy as s
from functools import lru_cache
from itertools import product
from pathlib import Path
import pickle, json, time
OUT=Path(__file__).resolve().parents[1]/'results'
OUT.mkdir(exist_ok=True)
u,v,x,z,xh,y,delta,d=s.symbols('u v x z xh y delta d', real=True)
K2,L2,Q2,KL,KQ,LQ=s.symbols('K2 L2 Q2 KL KQ LQ', real=True)
eK,eL,eQ,fK,fL,fQ,ef=s.symbols('eK eL eQ fK fL fQ ef', real=True)
N=8
# P,R,K,L,Q,e,f,unused. Transverse invariants K2 etc are Euclidean positive.
basis=lambda i: tuple(s.Integer(i==j) for j in range(N))
P,R,K,L,Q,e,f,U=[basis(i) for i in range(N)]
add=lambda *args: tuple(sum(a[i] for a in args) for i in range(N))
scale=lambda c,a: tuple(c*t for t in a)
sub=lambda a,b:add(a,scale(-1,b))
G={(0,1):1,(2,2):-K2,(3,3):-L2,(4,4):-Q2,(2,3):-KL,(2,4):-KQ,(3,4):-LQ,
   (2,5):eK,(3,5):eL,(4,5):eQ,(2,6):fK,(3,6):fL,(4,6):fQ,(5,6):ef}
@lru_cache(None)
def dot(a,b):
    ans=0
    for i,ai in enumerate(a):
        if ai==0: continue
        for j,bj in enumerate(b):
            if bj==0: continue
            gij=G.get(tuple(sorted((i,j))),0)
            if gij: ans+=ai*bj*gij
    return s.expand(ans)
# term = coefficient, metric edges, vector attachments

def V(p,q,r,a,b,c):
    return [(1,((a,b),),((c,sub(p,q)),)),(1,((b,c),),((a,sub(q,r)),)),(1,((c,a),),((b,sub(r,p)),))]
def T(p,q,a,b):
    return [(dot(p,q),((a,b),),()),(-1,(),((a,q),(b,p)))]
def metric_term(c,*edges): return (s.sympify(c),tuple(edges),())
def tensor_product(A,B):
    return [(ca*cb,ga+gb,va+vb) for ca,ga,va in A for cb,gb,vb in B]

def contract(terms):
    # All index occurrences are joined by the lower metrics of sewn propagators.
    edges=[]; attachments=[]; coefficient=1
    for c,gs,vs in terms:
        coefficient*=c;edges.extend(gs);attachments.extend(vs)
    parent={}
    def root(a):
        parent.setdefault(a,a)
        if parent[a]!=a: parent[a]=root(parent[a])
        return parent[a]
    def union(a,b): parent[root(a)]=root(b)
    for a,b in edges: union(a,b)
    for a,_ in attachments: root(a)
    comp={root(a):[] for a in parent}
    for a,vec in attachments: comp[root(a)].append(vec)
    for vs in comp.values():
        if len(vs)==0: coefficient*=d
        elif len(vs)==2: coefficient*=dot(vs[0],vs[1])
        else: raise ValueError(('not a fully sewn tensor',vs))
    return coefficient

def sew(*ts):
    return s.Add(*(contract(terms) for terms in product(*ts)))

k1=add(scale(x-z,P),sub(K,L),scale(u,R))
k2=add(scale(z,P),L,scale(v-u,R))
k3=add(scale(1-x,P),scale(-1,K),scale(-v,R))
m=add(scale(xh-x,P),sub(Q,K),scale(y-v,R))
n=add(scale(x-xh,P),sub(K,Q),scale(1-y+v,R))
ks=[k1,k2,k3]
pairs=[(0,1,2),(1,2,0),(2,0,1)]
# Source tensor labels: external a, daughters i,j,k. Pair internal t.
labels=['i','j','k']
source=[]
for I,J,H in pairs:
    q=add(ks[I],ks[J]); den=dot(q,q)+s.I*delta
    vi=V(P,scale(-1,q),scale(-1,ks[H]),'a','t',labels[H])
    vj=V(q,scale(-1,ks[I]),scale(-1,ks[J]),'t',labels[I],labels[J])
    source.append((tensor_product(vi,vj),den))
# Physical f^{bcB} delta^{dC} color sum gives weights 1,-1/2,-1/2.
source.append(([
 metric_term(s.Rational(3,2),('a','j'),('i','k')),
 metric_term(-s.Rational(3,2),('a','i'),('j','k'))],s.Integer(1)))
weights=[1,s.Rational(-1,2),s.Rational(-1,2),1]
# First hard scalar 3-gluon current: contact + three pair channels.
hard=[(V(k1,k2,m,'i','j','b'),s.Integer(1))]
hks=[k1,k2,m]; hls=['i','j','b']
for I,J,H in pairs:
    q=add(hks[I],hks[J]);den=dot(q,q)+s.I*delta
    hard.append((tensor_product(V(hks[I],hks[J],scale(-1,q),hls[I],hls[J],'h'),T(q,hks[H],'h',hls[H])),den))
hard2=T(k3,n,'k','c')
opposite=V(R,scale(-1,m),scale(-1,n),'A','b','c')
pol=[(1,(),(('a',e),('A',f)))]
external_den=s.prod(dot(k,k)+s.I*delta for k in (k1,k2,k3,m,n))

if __name__=='__main__':
    data=[];tic=time.time()
    for si,(st,sd) in enumerate(source):
      for hi,(ht,hd) in enumerate(hard):
        numerator=weights[si]*sew(st,ht,hard2,opposite,pol)
        den=sd*hd*external_den
        dd=sum(s.Poly(t,u).degree() for t in [sd,hd]+[dot(k,k)+s.I*delta for k in (k1,k2,k3,m,n)])
        record={'source':si,'hard':hi,'numerator':numerator,'denominator':den,'source_den':sd,'hard_den':hd,'ddegree':dd}
        data.append(record)
        print(f'source={si} hard={hi} denominator_degree={dd} factored_terms={len(s.Add.make_args(numerator))} elapsed={time.time()-tic:.1f}',flush=True)
        with open(OUT/'scalar_exact_partial.pkl','wb') as fh:pickle.dump({'data':data,'external_den':external_den},fh)
    with open(OUT/'scalar_exact.pkl','wb') as fh:pickle.dump({'symbols':(u,v,x,z,xh,y,delta,d,K2,L2,Q2,KL,KQ,LQ,eK,eL,eQ,fK,fL,fQ,ef),'data':data,'external_den':external_den},fh)
    with open(OUT/'scalar_exact_terms.txt','w') as fh:
      for r in data:
       fh.write(f"SOURCE {r['source']} HARD {r['hard']}\nN = {s.sstr(r['numerator'])}\nD = {s.sstr(r['denominator'])}\n\n")
    print('Saved exact d-dimensional generic-transverse 16-term scalar rational integrand.',flush=True)
