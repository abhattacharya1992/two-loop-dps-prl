#!/usr/bin/env python3
"""Laurent extraction that expands only in u, not all kinematic symbols."""
import sys,pickle,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).parent))
from exact_scalar import *
@lru_cache(None)
def upoly(expr):
    if not expr.has(u):return ((0,expr),)
    if expr==u:return ((1,s.Integer(1)),)
    if expr.is_Add:
      temp={}
      for a in expr.args:
        for k,c in upoly(a):temp.setdefault(k,[]).append(c)
      return tuple((k,s.Add(*cs)) for k,cs in sorted(temp.items()))
    if expr.is_Mul:
      coeff={0:s.Integer(1)}
      for a in expr.args:
        temp={}
        for k,c in upoly(a):
          for j,b in coeff.items():temp.setdefault(k+j,[]).append(c*b)
        coeff={k:s.Add(*cs) for k,cs in temp.items()}
      return tuple(sorted(coeff.items()))
    if expr.is_Pow and expr.exp.is_Integer and expr.exp>=0:
      coeff={0:s.Integer(1)}
      pp=upoly(expr.base)
      for _ in range(int(expr.exp)):
        temp={}
        for k,c in pp:
          for j,b in coeff.items():temp.setdefault(k+j,[]).append(c*b)
        coeff={k:s.Add(*cs) for k,cs in temp.items()}
      return tuple(sorted(coeff.items()))
    raise ValueError(expr)

def extract(rec):
    pp=dict(upoly(rec['numerator']))
    factors=[dot(k,k)+s.I*delta for k in (k1,k2,k3,m,n)]+[rec['source_den'],rec['hard_den']]
    fp=[dict(upoly(t)) for t in factors]
    degree=sum(max(p) for p in fp)
    lead=s.prod(p[max(p)] for p in fp)
    b1=sum(p.get(max(p)-1,0)/p[max(p)] for p in fp)
    b2=sum(p.get(max(p)-2,0)/p[max(p)] for p in fp)+sum(fp[i].get(max(fp[i])-1,0)*fp[j].get(max(fp[j])-1,0)/(fp[i][max(fp[i])]*fp[j][max(fp[j])]) for i in range(len(fp)) for j in range(i+1,len(fp)))
    # Only degrees >= degree-1 can affect polynomial + residue at infinity.
    clean={k:s.expand(c) for k,c in pp.items() if k>=degree-1}
    highest=max((k for k,c in clean.items() if c!=0),default=degree-2)-degree
    assert highest<=1,('unexpected higher polynomial',highest)
    coeff={}
    if highest>=1:coeff[1]=clean.get(degree+1,0)/lead
    if highest>=0:coeff[0]=clean.get(degree,0)/lead-b1*coeff.get(1,0)
    coeff[-1]=clean.get(degree-1,0)/lead-b1*coeff.get(0,0)-b2*coeff.get(1,0)
    return {'source':rec['source'],'hard':rec['hard'],'ndegree':highest+degree,'ddegree':degree,'coeff':coeff}
if __name__=='__main__':
    with open(OUT/'scalar_exact.pkl','rb') as fh:raw=pickle.load(fh)
    results=[];tic=time.time()
    for rec in raw['data']:
      rr=extract(rec);results.append(rr)
      print(f"source={rr['source']} hard={rr['hard']} degree={rr['ndegree']}/{rr['ddegree']} exponents={list(rr['coeff'])} elapsed={time.time()-tic:.1f}",flush=True)
      with open(OUT/'scalar_laurent_partial.pkl','wb') as fh:pickle.dump(results,fh)
    with open(OUT/'scalar_laurent.pkl','wb') as fh:pickle.dump(results,fh)
    with open(OUT/'scalar_laurent_terms.txt','w') as fh:
      for r in results:
        fh.write(f"SOURCE {r['source']} HARD {r['hard']}, DEGREES {r['ndegree']}/{r['ddegree']}\n")
        for a,c in r['coeff'].items():fh.write(f"u^{a}: {s.sstr(c)}\n")
    print('DONE',flush=True)
