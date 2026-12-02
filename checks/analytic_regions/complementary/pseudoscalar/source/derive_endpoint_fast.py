#!/usr/bin/env python3
from derive_endpoint import *
from functools import lru_cache
DEPTH=4
@lru_cache(None)
def smallpoly(expr):
    if not expr.has(lam):return ((0,expr),)
    if expr==lam:return ((1,s.Integer(1)),)
    if expr.is_Add:
      out={}
      for arg in expr.args:
       for n,coef in smallpoly(arg):out[n]=out.get(n,0)+coef
      return tuple(out.items())
    if expr.is_Mul:
      out={0:s.Integer(1)}
      for arg in expr.args:
       nxt={}
       for n,c in out.items():
        for j,b in smallpoly(arg):
         if n+j<=DEPTH:nxt[n+j]=nxt.get(n+j,0)+c*b
       out=nxt
      return tuple(out.items())
    if expr.is_Pow and expr.exp.is_Integer and expr.exp>=0:
      out={0:s.Integer(1)}
      base=smallpoly(expr.base)
      for _ in range(int(expr.exp)):
       nxt={}
       for n,c in out.items():
        for j,b in base:
         if n+j<=DEPTH:nxt[n+j]=nxt.get(n+j,0)+c*b
       out=nxt
      return tuple(out.items())
    raise ValueError(expr)

def fastcoeffs(st,ht,weight):
    coeffs={i:[] for i in range(DEPTH+1)}
    for ts in product(lift(st),ht,hard2_A,lift(opposite),lift(pol)):
      ex=weight*contract_eps(ts)
      if not ex:continue
      sp=smallpoly(ex.xreplace(scale_sub))
      for i,c in sp:coeffs[i].append(s.expand(c))
    return {i:s.factor(s.Add(*vs)) for i,vs in coeffs.items() if vs}

if __name__=='__main__':
    start=time.time();records=[]
    for si,(st,sd) in enumerate(source):
      for hi,(ht,hd) in enumerate(hard_A):
        coeffs=fastcoeffs(st,ht,weights[si])
        rec={'source':si,'hard':hi,'N':coeffs,'source_den':den_coeffs(sd),'hard_den':den_coeffs(hd)}
        records.append(rec)
        print('source',si,'hard',hi,'nonzero',[(i,s.count_ops(c)) for i,c in coeffs.items() if c!=0], 'elapsed',round(time.time()-start,2),flush=True)
        with open(OUT/'endpoint_A_fast_fresh.pkl','wb') as f0:pickle.dump(records,f0)
        with open(OUT/'endpoint_A_fast_fresh.txt','w') as f0:
          for rec in records:
           f0.write(f"SOURCE {rec['source']} HARD {rec['hard']}\nsource_den={rec['source_den']}\nhard_den={rec['hard_den']}\n")
           for i,c in rec['N'].items():f0.write(f"N_lam^{i}={c}\n")
           f0.write('\n')
    print('DONE',flush=True)
