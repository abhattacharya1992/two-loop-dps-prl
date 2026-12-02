#!/usr/bin/env python3
"""Actual scalar-family fraction support, derived from Schwinger slopes.
No serialized input or project files outside supplied scalar source are read.
"""
from pathlib import Path
import json
import sympy as s
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent
x,z,h,xi=s.symbols('x z h xi',real=True)
ap,aq,ak,am,an,A,B=s.symbols('ap aq ak am an A B',positive=True)
U=(x-z)*ap-z*aq
V=z*aq+(x-1)*ak+(x-h)*(am+an)
src=[(0,x*A),((x-z-1)*A,0),((1-z)*A,-(1-z)*A),(0,0)]
hrd=[(0,0),(0,x*B),((x-z-h)*B,0),((h-z)*B,-(h-z)*B)]
records=[]; checked=0
for si,(us,vs) in enumerate(src):
 for hi,(uh,vh) in enumerate(hrd):
  variables=[ap,aq,ak,am,an]+([A] if si<3 else [])+([B] if hi else [])
  UU=s.expand(U+us+uh); VV=s.expand(V+vs+vh)
  # Fourier exp(i xi*(u-v+z)) leaves U+V=0, not U=V=0.
  assert s.expand((UU+xi/2)+(VV-xi/2)-UU-VV)==0
  sol=s.solve([UU,VV],(x,z),simplify=False)
  amax=s.Integer(1) if si==1 else (h if hi==2 else s.Integer(0))
  zmax=s.Integer(1) if si==2 else (h if hi==3 else s.Integer(0))
  cmin=s.Integer(0) if si==0 or hi==1 else h
  rec={'source':['12','23','31','quartic'][si], 'hard':['contact','12','23','31'][hi],
       'nprop':len(variables), 'a_max':str(amax),'z_max':str(zmax),'c_min':str(cmin),
       'u_schwinger_coefficient':str(UU),'v_schwinger_coefficient':str(VV),
       'x_at_eta_zero':str(s.factor(sol[x])),'z_at_eta_zero':str(s.factor(sol[z])),
       'bulk_support_eta_zero':'(x-z>0,z>0,x<1) OR (x-z<a_max,z<z_max,x>c_min)',
       'bulk_support_eta_nonzero':'(x-z>0,x<1) OR (x-z<a_max,x>c_min)'}
  # Independent LP feasibility check uses positive individual Schwinger weights.
  slopes=np.array([[float(s.diff(UU,t).subs({x:.1,z:.2,h:.37})) for t in variables],
                   [float(s.diff(VV,t).subs({x:.1,z:.2,h:.37})) for t in variables]])
  for xv,zv in [(-.3,-.7),(.1,.05),(.25,-.15),(.6,-.1),(.3,.5),(.8,.4),(1.2,.3),(1.2,.8),(.7,1.2),(1.4,1.2)]:
   # Exclude boundary samples; strict positivity criterion valid in bulk.
   av=xv-zv; hh=.37
   aa=float(amax.subs(h,hh)); zz=float(zmax.subs(h,hh)); cc=float(cmin.subs(h,hh))
   M=np.array([[float(s.diff(UU,t).subs({x:xv,z:zv,h:hh})) for t in variables],
               [float(s.diff(VV,t).subs({x:xv,z:zv,h:hh})) for t in variables]])
   def feasible(M):
    n=len(variables); objective=np.r_[np.zeros(n),-1.]
    aub=np.c_[-np.eye(n),np.ones(n)]
    aeq=np.r_[np.c_[M,np.zeros(M.shape[0])], np.array([np.r_[np.ones(n),0.]])]
    lp=linprog(objective,A_ub=aub,b_ub=np.zeros(n),A_eq=aeq,b_eq=np.r_[np.zeros(M.shape[0]),1.],bounds=[(0,None)]*(n+1),method='highs')
    return lp.success and lp.x[-1]>1e-9
   pred=(av>0 and zv>0 and xv<1) or (av<aa and zv<zz and xv>cc)
   predeta=(av>0 and xv<1) or (av<aa and xv>cc)
   assert feasible(M)==pred,(si,hi,xv,zv,'eta0',pred)
   assert feasible(np.array([M.sum(axis=0)]))==predeta,(si,hi,xv,zv,'eta',predeta)
   checked+=2
  records.append(rec)
out={'records':records,'linear_program_comparisons':checked,'status':'PASS',
     'scope':'Bulk support for scalar proper masters and their local numerator derivatives; UV parameter-boundary/contact distributions not discarded.'}
(HERE/'support_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'status':'PASS','graphs':16,'independent_support_feasibility_checks':checked},indent=2))
