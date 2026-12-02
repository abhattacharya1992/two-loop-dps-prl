#!/usr/bin/env python3
from derive_endpoint import *
from pathlib import Path
raw=pickle.load(open(OUT/'all16_leading_fresh.pkl','rb'))
rat=s.Rational
report=[]
for N,ei,fi,ev in [(4,1,1,False),(5,1,2,True),(6,1,1,True),(7,2,1,True)]:
 data=pickle.load(open(OUT/f'endpoint_components_d{N}_pol{ei}{fi}_ev{int(ev)}.pkl','rb'))['data']
 kk=[rat(1,3),rat(1,4),rat(1,11) if ev else 0];ll=[rat(1,7),rat(-1,5),rat(-1,13) if ev else 0];qq=[rat(1,6),rat(1,8),0]
 eu=lambda a,b:sum(ai*bi for ai,bi in zip(a,b))
 vals={K2:eu(kk,kk),L2:eu(ll,ll),Q2:eu(qq,qq),KL:eu(kk,ll),KQ:eu(kk,qq),LQ:eu(ll,qq),eK:-kk[ei-1],eL:-ll[ei-1],eQ:-qq[ei-1],fK:-kk[fi-1],fL:-ll[fi-1],fQ:-qq[fi-1],ef:-int(ei==fi)}
 ss={xh:rat(3,5),y:rat(2,5),Uu:rat(7,13),Vv:rat(-2,9),Z:rat(3,8),chi:rat(2,7),d:N};ss.update(vals)
 for old,new in barreplace.items():
  vv=vals[old]
  if old==K2:vv-=kk[2]**2
  if old==L2:vv-=ll[2]**2
  if old==KL:vv-=kk[2]*ll[2]
  ss[new]=vv
 checks=0
 for abstract,component in zip(raw,data):
  assert (abstract['source'],abstract['hard'])==(component['source'],component['hard'])
  poly=s.Poly(component['numerator'],next(a for a in component['numerator'].free_symbols if str(a)=='lam')) if component['numerator']!=0 else None
  for power in range(3):
   aa=abstract['N'].get(power,0)
   aa=s.sympify(aa).xreplace(ss)
   cc=poly.nth(power) if poly is not None else 0
   diff=s.factor(aa-cc)
   assert diff==0,(N,ei,fi,ev,abstract['source'],abstract['hard'],power,diff)
   checks+=1
 print('d',N,'pol',ei,fi,'evanescent',ev,'PASS',checks,'independent exact leading coefficients',flush=True)
 report.append({'dimension':N,'polarization':[ei,fi],'evanescent_momenta':ev,'exact_coefficients_checked':checks,'pass':True})
(OUT/'component_checks.json').write_text(json.dumps(report,indent=2)+'\n')
