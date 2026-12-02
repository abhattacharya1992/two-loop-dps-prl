#!/usr/bin/env python3
"""Fresh source-level pseudoscalar sewing in the ell-Glauber endpoint.
No archived results are read. Physical epsilon and full-d metric stay distinct.
"""
from pseudoscalar_tensors import *
import json
lam,chi,Z,Uu,Vv,db=s.symbols('lam chi Z U V db',real=True)
scale_sub={x:xh+lam**2*chi,z:lam**2*Z,u:lam**2*Uu,v:lam**2*Vv,delta:lam**2*db}
scale_sub.update({a:lam**2*a for a in (K2,L2,Q2,KL,KQ,LQ,barK2,barL2,barQ2,barKL,barKQ,barLQ)})
scale_sub.update({a:lam*a for a in (eK,eL,eQ,fK,fL,fQ,bareK,bareL,bareQ,barfK,barfL,barfQ)})

def endpoint_poly(expr):
    return s.Poly(s.expand(expr.xreplace(scale_sub)),lam)

def numerator_coeffs(S,H,weight,depth=6):
    coeffs={i:[] for i in range(depth+1)}
    for ts in product(lift(S),H,hard2_A,lift(opposite),lift(pol)):
        expr=weight*contract_eps(ts)
        if not expr:continue
        for (i,),v0 in endpoint_poly(expr).terms():
            if i<=depth:coeffs[i].append(v0)
    return {i:s.factor(s.Add(*vs)) for i,vs in coeffs.items() if vs}

def den_coeffs(expr):
    return dict((i[0],s.factor(v0)) for i,v0 in endpoint_poly(expr).terms())

if __name__=='__main__':
    start=time.time();records=[]
    for si,(st,sd) in enumerate(source):
      for hi,(ht,hd) in enumerate(hard_A):
        coeffs=numerator_coeffs(st,ht,weights[si])
        rec={'source':si,'hard':hi,'N':coeffs,'source_den':den_coeffs(sd),'hard_den':den_coeffs(hd)}
        records.append(rec)
        print('source',si,'hard',hi,'nonzero',[(i,s.count_ops(c)) for i,c in coeffs.items() if c!=0], 'elapsed',round(time.time()-start,2),flush=True)
        with open(OUT/'endpoint_A_fresh.pkl','wb') as f0:pickle.dump(records,f0)
    with open(OUT/'endpoint_A_fresh.txt','w') as f0:
      for rec in records:
       f0.write(f"SOURCE {rec['source']} HARD {rec['hard']}\nsource_den={rec['source_den']}\nhard_den={rec['hard_den']}\n")
       for i,c in rec['N'].items():
        f0.write(f"N_lam^{i}={c}\n")
       f0.write('\n')
    with open(OUT/'endpoint_denominators.txt','w') as f0:
      for name,vec in [('p',k1),('ell',k2),('k',k3),('m',m),('n',n)]:
       f0.write(f"{name}: {den_coeffs(dot(vec,vec)+s.I*delta)}\n")
    print('DONE',flush=True)
