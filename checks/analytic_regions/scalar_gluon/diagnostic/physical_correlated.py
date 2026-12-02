#!/usr/bin/env python3
"""Physical fixed-xh,y correlated longitudinal infinity of regenerated scalar.
No archived pickle is read. Here w=u-v+z fixes the physical rapidity momentum.
"""
from pathlib import Path
import sys,pickle,json,time
from functools import lru_cache
import sympy as s
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'regenerated/source'))
import exact_scalar as a
u,v,x,z,xh,y,delta,d=a.u,a.v,a.x,a.z,a.xh,a.y,a.delta,a.d
w=s.Symbol('w',real=True)
@lru_cache(None)
def pp(expr):
 if not expr.has(v):return ((0,expr),)
 if expr==v:return ((1,s.Integer(1)),)
 if expr.is_Add:
  out={}
  for arg in expr.args:
   for j,c in pp(arg):out.setdefault(j,[]).append(c)
  return tuple((j,s.Add(*cs)) for j,cs in sorted(out.items()))
 if expr.is_Mul:
  out={0:s.Integer(1)}
  for arg in expr.args:
   nxt={}
   for j,c in pp(arg):
    for k,b in out.items():nxt.setdefault(j+k,[]).append(c*b)
   out={j:s.Add(*cs) for j,cs in nxt.items()}
  return tuple(sorted(out.items()))
 if expr.is_Pow and expr.exp.is_Integer and expr.exp>=0:
  out={0:s.Integer(1)}
  for _ in range(int(expr.exp)):
   nxt={}
   for j,c in pp(expr.base):
    for k,b in out.items():nxt.setdefault(j+k,[]).append(c*b)
   out={j:s.Add(*cs) for j,cs in nxt.items()}
  return tuple(sorted(out.items()))
 raise ValueError(expr)

def extract(rec):
 n=rec['numerator'].subs(u,v+w-z)
 factors=[a.dot(k,k)+s.I*delta for k in (a.k1,a.k2,a.k3,a.m,a.n)]+[rec['source_den'],rec['hard_den']]
 fps=[]
 for f in factors:
  fp={j:s.expand(c) for j,c in pp(f.subs(u,v+w-z))};fp={j:c for j,c in fp.items() if c!=0};fps.append(fp)
 deg=sum(max(f) for f in fps);lead=s.prod(f[max(f)] for f in fps)
 b1=sum(f.get(max(f)-1,0)/f[max(f)] for f in fps)
 np=dict(pp(n));out={}
 for j in sorted(np,reverse=True):
  if j<deg-1:break
  c=s.expand(np[j])
  if c!=0:out[j-deg]=c
 if any(j>1 for j in out):raise ValueError(('high degree',rec['source'],rec['hard'],list(out)))
 c1=out.get(1,0)/lead;c0=out.get(0,0)/lead-b1*c1;cm1=out.get(-1,0)/lead-b1*c0
 return {'source':rec['source'],'hard':rec['hard'],'degree':deg,'C1':s.factor(c1),'C0':s.factor(c0),'Cm1':s.factor(cm1)}

if __name__=='__main__':
 with open(root/'regenerated/results/scalar_exact.pkl','rb') as f: raw=pickle.load(f)
 data=[];tic=time.time()
 for rec in raw['data']:
  if rec['hard']==1:continue
  print('start',rec['source'],rec['hard'],round(time.time()-tic,1),flush=True)
  rr=extract(rec);data.append(rr)
  print('done',rr['source'],rr['hard'],rr['degree'],[(k,len(str(rr[k]))) for k in ['C1','C0','Cm1']],round(time.time()-tic,1),flush=True)
  with open(root/'diagnostic/physical_correlated_partial.pkl','wb') as f:pickle.dump(data,f)
 import wilson_scalar as ws
 J=a.tensor_product(a.tensor_product(ws.Krule,ws.coefficients['leading']),ws.Pibar)
 J=[(-c,gs,vs) for c,gs,vs in J]
 for si,(S,sd) in enumerate(a.source):
  rec={'source':si,'hard':'Wilson_leading','numerator':a.weights[si]*a.sew(S,J,a.hard2,a.opposite,a.pol),'source_den':sd,'hard_den':s.Integer(1)}
  print('start Wilson',si,round(time.time()-tic,1),flush=True)
  rr=extract(rec);data.append(rr)
  print('done Wilson',si,rr['degree'],[(k,len(str(rr[k]))) for k in ['C1','C0','Cm1']],round(time.time()-tic,1),flush=True)
 with open(root/'diagnostic/physical_correlated.pkl','wb') as f:pickle.dump(data,f)
 (root/'diagnostic/physical_correlated_terms.json').write_text(json.dumps([{k:str(v) if k in ['C1','C0','Cm1'] else v for k,v in r.items()} for r in data],indent=2))
 for key in ['C1','C0']:
  res=s.factor(sum((-1 if r['hard']=='Wilson_leading' else 1)*r[key] for r in data));(root/f'diagnostic/physical_{key}.txt').write_text(str(res)+'\n');print(key,res,flush=True)
