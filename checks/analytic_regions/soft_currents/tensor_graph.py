#!/usr/bin/env python3
"""Phase-IV local copy of the abstract Lorentz-index contraction helper.

Copied from the independent Phase-III helper; no protected-directory
imports. Fixed to a degree-two soft expansion for the new hard-tree sum.
"""
import itertools
from functools import lru_cache
from types import SimpleNamespace
import sympy as s
args=SimpleNamespace(longitudinal_weight=1,loop_weight=1,max_degree=2)
d,x,y,alpha,beta,a,c=s.symbols('d x y alpha beta a c')
ZERO=s.S(0);ONE=s.S(1)

# Vector basis P,R,K,Q,L,E,F. E and F are arbitrary physical transverse
# parent polarizations. A vector is three lambda coefficients, each a
# seven-component tuple. Invariants use the positive Euclidean sign.
def vec(order,basis,coef=ONE):
 v=[[ZERO]*7 for _ in range(3)];v[order][basis]=s.sympify(coef);return tuple(tuple(z) for z in v)
def add(*vs):return tuple(tuple(s.expand(sum(v[n][j] for v in vs)) for j in range(7)) for n in range(3))
def scale(t,v):return tuple(tuple(s.expand(t*z) for z in row) for row in v)
def neg(v):return scale(-1,v)
P,R=vec(0,0),vec(0,1);E,F=vec(0,5),vec(0,6)
K,Q,L=vec(1,2),vec(1,3),vec(1,4)
ell=add(L,vec(args.longitudinal_weight,0,a),vec(args.longitudinal_weight,1,c))
k=add(scale(x,P),K,vec(args.loop_weight,0,alpha),vec(args.loop_weight,1,beta))
p3=add(scale(x,P),scale(y,R),Q)

def invariant(i,j,physical=False):
 if i>j:i,j=j,i
 if (i,j)==(0,1):return ONE
 if i<2 or j<2:return ZERO
 names=['P','R','K','Q','L','E','F']
 # E,F themselves live in the physical subspace; their contractions with
 # any vector are identical for full and projected metrics.
 suffix='p' if physical and i<5 and j<5 else ''
 return -s.Symbol(names[i]+names[j]+suffix)

@lru_cache(None)
def dotpoly(u,v,physical=False):
 return tuple(s.expand(sum(u[j][i]*v[n-j][h]*invariant(i,h,physical)
      for j in range(n+1) for i in range(7) for h in range(7)
      if u[j][i]!=0 and v[n-j][h]!=0)) for n in range(3))

def poly_times(factors):
 """Exact coefficients through degree two, without expanding higher orders."""
 out=[ONE,ZERO,ZERO]
 for f in factors:
  out=[sum(out[j]*f[n-j] for j in range(n+1)) if n<=args.max_degree else ZERO for n in range(3)]
 return out

counter=0
def nodes(n):
 global counter
 r=list(range(counter,counter+n));counter+=n;return r

# A term is (scalar coefficient polynomial, metric edges, vector endpoints).
def term(coef=1,edges=(),vectors=()):return ((s.sympify(coef),ZERO,ZERO),tuple(edges),tuple(vectors))
def gamma_terms(ids,ps):
 i,j,h=ids;u,v,w=ps
 return [term(edges=[(i,j,False)],vectors=[(h,add(u,neg(v)))]),
         term(edges=[(j,h,False)],vectors=[(i,add(v,neg(w)))]),
         term(edges=[(h,i,False)],vectors=[(j,add(w,neg(u)))])]

def beam(parent,h1,h2,soft,pol,site,hard_ids):
 """Return actual two-cubic radiative splitting graph in ordered Gamma convention."""
 blocks=[];edges=[];ends=[]
 if site in (1,2):
  ep,u,v=nodes(3);a0,b0,rho=nodes(3)
  h=h1 if site==1 else h2;hs=add(h,soft)
  blocks.append(gamma_terms((ep,u,v),(neg(parent),hs,h2) if site==1 else (neg(parent),h1,hs)))
  blocks.append(gamma_terms((a0,b0,rho),(neg(hs),h,soft)))
  edges += [(u if site==1 else v,a0,False),(b0,hard_ids[site-1],False),
            (v if site==1 else u,hard_ids[1 if site==1 else 0],False)]
  ends.append((ep,pol))
 else:
  ep,u,rho=nodes(3);v,a0,b0=nodes(3);par=add(parent,neg(soft))
  blocks.append(gamma_terms((ep,u,rho),(neg(parent),par,soft)))
  blocks.append(gamma_terms((v,a0,b0),(neg(par),h1,h2)))
  edges += [(u,v,False),(a0,hard_ids[0],False),(b0,hard_ids[1],False)]
  ends.append((ep,pol))
 return blocks,edges,ends,rho

def hard_H(ids,u,v):
 i,j=ids
 return [(dotpoly(u,v),((i,j,False),),()),term(-1,vectors=[(i,v),(j,u)])]

def eps_pair(hard1,hard2,ps):
 """epsilon^abcd epsilon^efgh = -det(bar g), exactly in the HV prescription."""
 m,n,r,t=nodes(4);left=list(hard1)+[m,n];right=list(hard2)+[r,t]
 ends=((m,ps[0]),(n,ps[1]),(r,ps[2]),(t,ps[3]))
 out=[]
 for perm in itertools.permutations(range(4)):
  parity=(-1)**sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
  out.append(term(-parity,[(left[i],right[perm[i]],True) for i in range(4)],ends))
 return out

def evaluate(blocks,fixed_edges,fixed_vectors):
 totals=[ZERO,ZERO,ZERO];cycle_max=0;dcycle_max=0;barcycle_max=0;terms=0;nonnull=0
 for selected in itertools.product(*blocks):
  terms+=1;edges=list(fixed_edges);ends=list(fixed_vectors);factors=[]
  for coef,ed,ve in selected:factors.append(coef);edges.extend(ed);ends.extend(ve)
  parent={};hasbar={}
  def find(i):
   parent.setdefault(i,i);hasbar.setdefault(i,False)
   while parent[i]!=i:
    parent[i]=parent[parent[i]];i=parent[i]
   return i
  for i,j,bar in edges:
   u,v=find(i),find(j)
   if u!=v:
    parent[v]=u;hasbar[u]=hasbar[u] or hasbar[v]
   hasbar[find(u)]|=bar
  groups={}
  for i,v in ends:groups.setdefault(find(i),[]).append(v)
  roots={find(i) for i in parent}
  loops=0;dloops=0;barloops=0
  for root in roots:
   ve=groups.get(root,[])
   if len(ve)==0:
    loops+=1
    if hasbar[find(root)]:barloops+=1
    else:dloops+=1
    factors.append((s.Integer(4) if hasbar[find(root)] else d,ZERO,ZERO))
   elif len(ve)==2:factors.append(dotpoly(ve[0],ve[1],hasbar[find(root)]))
   else:raise ArithmeticError(('bad index component',root,len(ve)))
  cycle_max=max(cycle_max,loops);dcycle_max=max(dcycle_max,dloops);barcycle_max=max(barcycle_max,barloops)
  value=poly_times(factors)
  if any(z!=0 for z in value):nonnull+=1
  totals=[totals[n]+value[n] for n in range(3)]
 return [s.expand(z) for z in totals],{'metric_monomials':terms,'nonzero_before_sum':nonnull,'max_free_metric_cycles':cycle_max,
   'max_d_cycles':dcycle_max,'max_physical_rank4_cycles':barcycle_max}

