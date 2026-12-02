#!/usr/bin/env python3
import itertools as it
import sympy as s
from sympy.physics.matrices import mgamma
import verify_quark_soft as q
from verify_dimensional_soft import R,Z,D,kk,kl,ll
# p.n=1. Explicit matrices use p=(1,0,0,1), n=(1/2,0,0,-1/2).
ga=[mgamma(i) for i in range(4)]
M=[ga[0]-ga[3],(ga[0]+ga[3])/2,-ga[1],-ga[2]]
v=lambda a:tuple(R(i) for i in (*a,0,0))
sl=lambda a:sum((i*m for i,m in zip(a,M)),s.zeros(4))
prod=lambda seq:s.prod(seq,start=s.eye(4))
vv=[(2,3,1,-2),(1,-2,3,1),(-1,4,0,2),(3,-1,2,1),(1,1,-1,-2),(2,1,-3,1)]
for k in (2,4,6):
    z=q.trace([v(a) for a in vv[:k]],0)
    assert z.as_expr()==s.expand(s.trace(prod([sl(a) for a in vv[:k]])))
count=0
for j in range(1,6):
    seq=[None]+[v(a) for a in vv[:j]]+[None]+[v(a) for a in vv[j:]]
    z=q.contracted(seq,0).as_expr().subs({s.Symbol('D'):4,s.Symbol('kk'):0,s.Symbol('kl'):0,s.Symbol('ll'):0})
    A=prod([sl(a) for a in vv[:j]]);B=prod([sl(a) for a in vv[j:]])
    want=sum(s.trace(ga[i]*A*ga[i]*B)*(1 if i==0 else -1) for i in range(4))
    assert s.expand(z-want)==0,(j,z,want);count+=1
# Explicit evanescent dependence is retained: Tr[gamma_mu Khat gamma^mu Khat].
assert q.contracted([None,q.BAS[4],None,q.BAS[4]],0)==4*(2-D)*kk
print('Independent explicit gamma-matrix trace checks:',3+count)
print('Symbolic evanescent trace check: PASS')
