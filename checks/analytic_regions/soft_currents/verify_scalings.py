#!/usr/bin/env python3
"""Continuous scaling check for the representative eikonal cross-pair.
Assumes the DPS transverse loop momentum is generic O(lambda), both incoming
energy offsets are nonzero O(lambda^2), and ell_T is O(lambda^c), c>=1.
Does not classify unexpanded QCD graphs or non-generic transverse endpoints.
"""
import itertools as it
import sympy as s
# inequalities in a,b,c: 0<=a,b<=2; c>=1; a+b>=2c
# This is exactly P=0 for P=max(a+b,2c)-min(a,2)-min(b,2).
A=s.Matrix([[-1,0,0],[0,-1,0],[1,0,0],[0,1,0],[0,0,-1],[-1,-1,2]])
B=s.Matrix([0,0,2,2,-1,0])
verts=set()
for inds in it.combinations(range(A.rows),3):
    M=A[list(inds),:];r=B[list(inds),:]
    if M.det()==0:continue
    v=M.inv()*r
    if all(z<=0 for z in A*v-B):verts.add(tuple(v))
expected={(0,2,1),(2,0,1),(2,2,1),(2,2,2)}
assert verts==expected,verts
# Soft central point on the edge between the two collinear vertices.
assert (s.Matrix([0,2,1])+s.Matrix([2,0,1]))/2==s.Matrix([1,1,1])
# Rational grid sanity/negative controls; the analytical equivalence is
# proved by max(a+b,2c)>=a+b>=min(a,2)+min(b,2), not by sampling.
count=0
for a,b,c in it.product([s.Rational(i,4) for i in range(13)],repeat=3):
    if c<1:continue
    power=max(a+b,2*c)-min(a,2)-min(b,2)
    assert power>=0
    assert (power==0)==all(z<=0 for z in A*s.Matrix([a,b,c])-B)
    count+=1
assert max(1+1,2*2)-min(1,2)-min(1,2)>0
print('Leading scaling polytope vertices:',sorted(verts))
print('Rational-grid consistency checks:',count)
print('PASS: no additional generic balance in this scalar cross-pair chart.')
