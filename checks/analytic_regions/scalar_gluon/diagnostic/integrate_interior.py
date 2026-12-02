#!/usr/bin/env python3
"""Regulator-preserving v-integration of the restricted numerator diagnostic.
Coordinate w=u-v+z retains R_eta=nu**eta*abs(w)**(-eta).
"""
from pathlib import Path
import sympy as s,json,time
b=Path(__file__).resolve().parent
sy={n:s.Symbol(n,real=True) for n in ['u','v','w','x','z','delta','d','h','K2','eK','fK','gK','ef','eg','fg']};sy['I']=s.I
globals().update(sy)
records=json.loads((b/'open_terms.json').read_text());data=[]
for r in records:
 if r['hard']==1:continue
 n=s.sympify(r['numerator_1'],locals=sy).subs(u,v+w-z)
 den=s.sympify(r['denominator'],locals=sy).subs(u,v+w-z)
 np=s.Poly(n,v);fps=[s.Poly(ff,v) for ff in s.Mul.make_args(den)];dd=sum(ff.degree() for ff in fps);dl=s.prod(ff.LC() for ff in fps)
 print(r['source'],r['hard'],np.degree(),dd,flush=True)
 if np.degree()>=dd:
  c0=s.factor(np.nth(dd)/dl);print('C0_v=',c0,flush=True);(b/'C0_v.txt').write_text(str(c0)+'\n')
 data.append({'source':r['source'],'hard':r['hard'],'v_n_degree':str(np.degree()),'v_d_degree':str(dd)})
(b/'v_degrees.json').write_text(json.dumps(data,indent=2))
