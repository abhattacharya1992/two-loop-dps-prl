#!/usr/bin/env python3
"""Exact soft expansion of the Ward-complete inter-hard gluon tree family.

The two H+3g (or A+3g) currents each contain two external-leg poles,
the effective cubic contact, and the hard tip. Their 4x4 products include
same-beam daughter exchange, reflected contacts, and double hard contacts.
Both collinear splitting numerators are retained at zero transverse
momentum: this isolates the promoted longitudinal sector, rather than
recomputing the established physical shifted-current contribution.

All fractions, longitudinal soft components, transverse invariants and
the spacetime dimension are symbolic. AA uses the HV epsilon determinant.
"""
from pathlib import Path
import argparse,itertools,json,time
import sympy as s
import tensor_graph as g

ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--model',choices=('H','A','both'),default='both')
args=ap.parse_args();BASE=Path(__file__).resolve().parent;START=time.time()
x,y,a,c,d=g.x,g.y,g.a,g.c,g.d

def eps_spec(ids,vs,coefficient=1):
 extra=g.nodes(len(vs))
 return (list(ids)+extra,tuple(zip(extra,vs)),s.S(coefficient))

def epsilon_pair(first,second):
 ids1,ends1,coef1=first;ids2,ends2,coef2=second
 ans=[]
 for perm in itertools.permutations(range(4)):
  parity=(-1)**sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
  ans.append(g.term(-parity*coef1*coef2,
      [(ids1[i],ids2[perm[i]],True) for i in range(4)],ends1+ends2))
 return ans

def inverse_series(dp):
 """Enough exact Laurent coefficients for degree-zero products of two currents."""
 if dp[0]!=0:
  return {0:1/dp[0],1:-dp[1]/dp[0]**2,
          2:dp[1]**2/dp[0]**3-dp[2]/dp[0]**2}
 if dp[1]!=0:
  return {-1:1/dp[1],0:-dp[2]/dp[1]**2,1:dp[2]**2/dp[1]**3}
 raise ArithmeticError('Unexpected zero leading hard-current denominator')

def current_term(kind,tag,k,r,q,ids):
 """M(k,r,q)=W + Gamma(q,k)T/Dk + Gamma(r,q)T/Dr + hard tip."""
 ki,ri,qi=ids;blocks=[];edges=[];ends=[];eps=None;den={0:s.S(1)}
 if tag=='C':
  if kind=='H':blocks.append(g.gamma_terms(ids,(k,r,q)))
  else:eps=eps_spec(ids,[g.add(k,r,q)],-1)
  return blocks,edges,ends,eps,den
 aa,bb=g.nodes(2)
 if tag=='k':
  p=g.add(q,k)
  blocks.append(g.gamma_terms((qi,ki,aa),(q,k,g.neg(p))))
  hardids=(bb,ri);hardvs=(p,r)
 elif tag=='r':
  p=g.add(r,q)
  blocks.append(g.gamma_terms((ri,qi,aa),(r,q,g.neg(p))))
  hardids=(bb,ki);hardvs=(p,k)
 elif tag=='T':
  p=g.add(k,r)
  blocks.append(g.gamma_terms((ki,ri,aa),(k,r,g.neg(p))))
  hardids=(bb,qi);hardvs=(p,q)
 else:raise ValueError(tag)
 edges.append((aa,bb,False))
 if kind=='H':blocks.append(g.hard_H(hardids,*hardvs))
 else:eps=eps_spec(hardids,hardvs)
 return blocks,edges,ends,eps,inverse_series(g.dotpoly(p,p))

def plain_split(parent,k,kb,pol,hardids):
 ep,aa,bb=g.nodes(3)
 return [g.gamma_terms((ep,aa,bb),(g.neg(parent),k,kb))],[(aa,hardids[0],False),(bb,hardids[1],False)],[(ep,pol)]

models=('H','A') if args.model=='both' else (args.model,)
tags=('k','r','C','T')
out={'scope':'Complete 4x4 inter-hard radiative-tree product, promoted zero-transverse collinear splitting sector, before soft integration.',
 'phase_convention':'Intrinsic outgoing rules QCD3=+g f Gamma, H2=i C T, H3=+g C f W, H4=-i g^2 C X. The raw hard current uses incoming k,r,q, so its common phase is -g C f and H3/tip both have relative +ig to H2. All four hard-current terms share this phase; reversing an odd cubic momentum routing must not be omitted.',
 'normalization':'External splitting numerators at K=U=0. The soft propagator, source jet residues, common color/coupling phase and rapidity regulator multiply the displayed hard-current product.',
 'kinematics':'k=xP, kb=(1-x)P, r=yR, rb=(1-y)R, q1=-ell, q2=+ell, ell=lambda*(aP+cR+L), P.R=1.',
 'terms':{},'summed_coefficients':{},'checks':{},'negative_controls':{},'failures':[]}
for kind in models:
 sums={z:s.S(0) for z in (-2,-1,0)}
 for tag1 in tags:
  for tag2 in tags:
   g.counter=0
   ha,hb,hc,hd,sa,sb=g.nodes(6)
   k,kb=g.scale(x,g.P),g.scale(1-x,g.P)
   r,rb=g.scale(y,g.R),g.scale(1-y,g.R)
   bs,es,vs=plain_split(g.P,k,kb,g.E,(ha,hb))
   bt,et,vt=plain_split(g.R,r,rb,g.F,(hc,hd))
   b1,e1,v1,ep1,den1=current_term(kind,tag1,k,r,g.neg(g.ell),(ha,hc,sa))
   b2,e2,v2,ep2,den2=current_term(kind,tag2,kb,rb,g.ell,(hb,hd,sb))
   blocks=bs+bt+b1+b2
   if kind=='A':blocks.append(epsilon_pair(ep1,ep2))
   actual,counts=g.evaluate(blocks,es+et+e1+e2+[(sa,sb,False)],vs+vt+v1+v2)
   coeffs={z:s.S(0) for z in (-2,-1,0)}
   for n,an in enumerate(actual):
    for p,dp in den1.items():
     for q,dq in den2.items():
      if n+p+q in coeffs:coeffs[n+p+q]+=an*dp*dq
   coeffs={z:s.factor(value) for z,value in coeffs.items()}
   label=f'{kind}_{tag1}-{tag2}'
   out['terms'][label]={'raw_numerator_coefficients':[str(s.factor(z)) for z in actual],
       'denominator_inverse_1':{str(z):str(v) for z,v in den1.items()},
       'denominator_inverse_2':{str(z):str(v) for z,v in den2.items()},
       'hard_product_coefficients':{str(z):str(v) for z,v in coeffs.items()},
       'metric_counts':counts}
   for z in sums:sums[z]+=coeffs[z]
   print(label,'coefficient[0]=',coeffs[0],'seconds',round(time.time()-START,2),flush=True)
  # No algebraic cancellation is assumed between partial rows.
 sums={z:s.factor(v) for z,v in sums.items()}
 out['summed_coefficients'][kind]={str(z):str(v) for z,v in sums.items()}
 out['checks'][kind]={f'complete_degree_{z}_sum_zero':v==0 for z,v in sums.items()}
 if not all(out['checks'][kind].values()):out['failures'].append(kind)
 cc=s.sympify(out['terms'][f'{kind}_C-C']['hard_product_coefficients']['0'],locals={str(z):z for z in (x,y,a,c,d,s.Symbol('EF'),s.Symbol('LL'))})
 out['negative_controls'][kind]={'missing_double_hard_contact_residual':str(-cc),'nonzero':cc!=0}
 assert cc!=0
out['elapsed_seconds']=time.time()-START
(BASE/f'hard_tree_soft_sum_{args.model}.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'sums':out['summed_coefficients'],'failures':out['failures'],'seconds':out['elapsed_seconds']},indent=2))
if out['failures']:raise SystemExit(1)
