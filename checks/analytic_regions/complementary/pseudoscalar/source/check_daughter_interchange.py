#!/usr/bin/env python3
from endpoint_components import *
import json,mpmath as mp
orig=calculate(5,'A',ei=1,fi=2,evanescent=True)['data'];swap=calculate(5,'A',ei=1,fi=2,evanescent=True,swap12=True)['data']
sm={0:0,1:2,2:1,3:3};hm={0:0,1:1,2:3,3:2}
for rec in swap:
 source=sm[rec['source']];hard=hm[rec['hard']];rr=next(r for r in orig if r['source']==source and r['hard']==hard)
 for key in ['numerator','source_den','hard_den','denominator']:
  assert s.expand(rec[key]-rr[key])==0,(rec['source'],rec['hard'],key)
print('all16 exact full-lambda A numerators/denominators invariant under daughter interchange, d5 with evanescent momenta: PASS')
# Constant transported leading regulator in p-soft chart. Both poles lower.
mp.mp.dps=50
y=mp.mpf('0.4');bg=mp.mpf('0.43')-mp.j/19;bw=-mp.j/23
ff=lambda Z:(1/(Z-bg)-1/(Z-bw))/(2*y)
val=mp.quad(ff,[-mp.inf,-2,-1,0,mp.mpf('.43'),1,2,mp.inf])/(2*mp.pi)
assert abs(val)<mp.mpf('1e-40')
print('p-soft paired Z integral with inherited smooth regulator =',val)
(OUT/'daughter_interchange_checks.json').write_text(json.dumps({'all16_full_polynomials_invariant':True,'dimension':5,'evanescent_momenta':True,'pair_integral':str(val),'original_regulator_transport':'nu^eta |x-zprime-uprime|^(-eta)','leading_p_soft_regulator':'nu^eta h^(-eta)','scope':'leading p-soft Glauber chart only; cusp outside region not discarded'},indent=2)+'\n')
