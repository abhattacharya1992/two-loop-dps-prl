#!/usr/bin/env python3
"""Formal-d six ordered vector numerators in the simultaneous Glauber region.

Input: Q.1a and Q.23 of the authorized frozen report only.
No fixed-dimensional gamma matrices; tr(1)=4, g^a_a=d.
All external incoming polarizations e,f are transverse; A,B are arbitrary
physical vector-current test polarizations.  Thus the result is the open tensor
contracted with e_mu f_nu A_rho1 B_rho2, without any Born normalization.
"""
from __future__ import annotations
import sympy as s
from functools import lru_cache
from itertools import product
from pathlib import Path
import json, time

OUT=Path(__file__).resolve().parent
d,x,y,sg,Z,U,T=s.symbols('d x y Sigma Z U T')
labels=('P','R','K','L','q','e','f','A','B')
transverse={'K','L','q','e','f'}
dotvars={}
def dot(a,b):
    if a>b:a,b=b,a
    if (a,b)==('P','R'):return s.S.One
    if a==b and a in ('P','R'):return s.S.Zero
    if (a in ('P','R') and b in transverse) or (b in ('P','R') and a in transverse):return s.S.Zero
    key=(a,b)
    if key not in dotvars:dotvars[key]=s.Symbol(a+b)
    return dotvars[key]

@lru_cache(None)
def trace(word):
    if not word:return s.Integer(4)
    if len(word)%2:return s.S.Zero
    first=word[0]
    return s.expand(sum((-1)**(i-1)*dot(first,word[i])*trace(word[1:i]+word[i+1:]) for i in range(1,len(word))))

@lru_cache(None)
def contracted(word):
    """Two 'I' slots are contracted with the complete d-dimensional metric."""
    pos=[i for i,a in enumerate(word) if a=='I']
    assert len(pos)==2
    i,j=pos
    inside=word[i+1:j]
    outside=word[j+1:]+word[:i]
    n=len(inside)
    val=(-1)**n*d*trace(inside+outside)
    for k,a in enumerate(inside):
        val+=2*(-1)**k*trace(inside[:k]+inside[k+1:]+(a,)+outside)
    return s.expand(val)

# Coefficients of lambda^0,1,2 in exact Q.1a routing.
routed={
 'p':[(0,x,'P'),(1,1,'K'),(1,-1,'L'),(2,-sg-Z,'P'),(2,U,'R')],
 'r':[(0,1-x,'P'),(1,-1,'K'),(2,sg,'P'),(2,-U-T,'R')],
 'm':[(0,y,'R'),(1,1,'q'),(1,-1,'K'),(2,sg,'P'),(2,-U-T,'R')],
 'r2':[(0,1-y,'R'),(1,1,'K'),(1,-1,'q'),(2,-sg,'P'),(2,U+T,'R')],
 'h':[(0,y,'R'),(1,1,'q'),(1,-1,'K'),(1,1,'L'),(2,sg+Z,'P'),(2,-U,'R')],
 'Q':[(0,x,'P'),(1,1,'K'),(2,-sg,'P'),(2,U+T,'R')],
 'bar':[(0,1-x,'P'),(1,1,'L'),(1,-1,'K'),(2,sg+Z,'P'),(2,-U,'R')],
 'ell':[(1,1,'L'),(2,Z,'P'),(2,T,'R')],
 'minusPell':[(0,-1,'P'),(1,-1,'L'),(2,-Z,'P'),(2,-T,'R')],
 'twoPell':[(0,2,'P'),(1,-1,'L'),(2,-Z,'P'),(2,-T,'R')],
}
def choices(v):return routed[v] if v in routed else [(0,1,v)]

def word_coeffs(word, maxpow=2, contracted_metric=False):
    choices_all=[choices(v) for v in word]
    ans=[s.S.Zero]*(maxpow+1)
    fn=contracted if contracted_metric else trace
    def rec(i,power,coeff,letters):
        if i==len(word):
            ans[power]+=coeff*fn(tuple(letters)); return
        for p,c,v in choices_all[i]:
            if power+p<=maxpow:rec(i+1,power+p,coeff*c,letters+[v])
    rec(0,0,s.S.One,[])
    return [s.factor(s.expand(a)) for a in ans]

def six_coefficients(maxpow=2):
    out={}
    for name,sign,word in [
        ('qh',1,('p','I','Q','e','r','B','r2','f','m','I','h','A')),
        ('barh',-1,('p','e','bar','I','r','B','r2','f','m','I','h','A')),
        ('qQ',-1,('p','I','Q','e','r','B','r2','f','m','A','Q','I')),
        ('barQ',1,('p','e','bar','I','r','B','r2','f','m','A','Q','I')),
    ]:
        out[name]=[sign*c for c in word_coeffs(word,maxpow,True)]
        print(name,'completed',flush=True)
    for name,sign in [('gh',1),('gQ',-1)]:
        def hard_tail(vertex):return (vertex,'h','A') if name=='gh' else ('A','Q',vertex)
        first=word_coeffs(('p','minusPell','r','B','r2','f','m')+hard_tail('e'),maxpow)
        second=word_coeffs(('p','I','r','B','r2','f','m')+hard_tail('I'),maxpow,True)
        third=word_coeffs(('p','e','r','B','r2','f','m')+hard_tail('twoPell'),maxpow)
        # (ell-S).e = 2 lambda L.e for physical incoming polarization.
        out[name]=[s.factor(first[k]+third[k]+(2*dot('L','e')*second[k-1] if k else 0))*sign for k in range(maxpow+1)]
        print(name,'completed',flush=True)
    return out

def main():
    t0=time.time(); out=six_coefficients()
    raw={k:{str(i):s.sstr(v) for i,v in enumerate(vals)} for k,vals in out.items()}
    (OUT/'formal_lp_results.json').write_text(json.dumps({'basis':'Minkowski scalar products; all K,L,q,e,f transverse; A,B arbitrary; tr(1)=4; d formal','numerators':raw,'elapsed_seconds':time.time()-t0},indent=2))
    with (OUT/'formal_lp_results.txt').open('w') as f:
        for name,vals in out.items():
            f.write(name+'\n')
            for i,val in enumerate(vals):f.write('lambda^'+str(i)+': '+str(val)+'\n')
    print('trace cache',trace.cache_info(),'contracted cache',contracted.cache_info(),flush=True)
    print('seconds',time.time()-t0,flush=True)
if __name__=='__main__':main()
