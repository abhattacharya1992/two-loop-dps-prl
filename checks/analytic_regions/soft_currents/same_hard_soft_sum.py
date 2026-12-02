#!/usr/bin/env python3
"""Actual promoted soft sum for a single corrected Hgg/Agg hard vertex.

Includes the daughter triangle soft region, both hard-cubic bubbles,
both tip soft regions, the QCD4--hard2 bubble, and the H4 tadpole with
its symmetry factor. The other hard vertex and both zero-transverse
splitting numerators are retained. All contractions are symbolic in d,
fractions and soft invariants, with an HV epsilon pair for AA.
"""
from pathlib import Path
import json,itertools,time
import sympy as s
import tensor_graph as g

BASE=Path(__file__).resolve().parent;START=time.time()
x,y,a,c,d=g.x,g.y,g.a,g.c,g.d

def eps_spec(ids,vs,coefficient=1):
 extra=g.nodes(len(vs));return(list(ids)+extra,tuple(zip(extra,vs)),s.S(coefficient))
def epsilon_pair(one,two):
 i1,e1,c1=one;i2,e2,c2=two;out=[]
 for perm in itertools.permutations(range(4)):
  sign=(-1)**sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
  out.append(g.term(-sign*c1*c2,[(i1[i],i2[perm[i]],True) for i in range(4)],e1+e2))
 return out
def inv(dp):
 if dp[0]!=0:return {0:1/dp[0],1:-dp[1]/dp[0]**2,2:dp[1]**2/dp[0]**3-dp[2]/dp[0]**2}
 return {-1:1/dp[1],0:-dp[2]/dp[1]**2,1:dp[2]**2/dp[1]**3}
def plain(parent,k,kb,pol,ids):
 ep,aa,bb=g.nodes(3)
 return [g.gamma_terms((ep,aa,bb),(g.neg(parent),k,kb))],[(aa,ids[0],False),(bb,ids[1],False)],[(ep,pol)]
def quartic_pair(ki,ri,hi,si):
 # c2=c3=C_A, c1=0 after the two hard-operator colors are contracted.
 return [g.term(2,[(ki,ri,False),(hi,si,False)]),
         g.term(-1,[(ki,si,False),(ri,hi,False)]),
         g.term(-1,[(ki,hi,False),(ri,si,False)])]

tags=('DD','H_r','H_k','T_r','T_k','Q4','H4')
weights={'DD':-s.S(1),'H_r':s.S(1),'H_k':-s.S(1),'T_r':s.S(1),'T_k':-s.S(1),'Q4':-s.S(1),'H4':-s.Rational(1,2)}
out={'scope':'Same-hard promoted longitudinal soft family, before soft integration; other hard vertex remains tree level.',
 'normalization':'Coefficient multiplies common g_s^2 C_A, soft propagator, collinear residues and Born external color. The displayed raw numerator includes the other hard tensor.',
 'weights':{k:str(v) for k,v in weights.items()},
 'multiplicity':'Triangle has its three distinct soft regions DD,T_r,T_k. Each H3 bubble has 1/2 graph symmetry and two equivalent soft endpoints, giving net 1. QCD4--H2 bubble likewise has net 1. H4 soft tadpole retains symmetry 1/2.',
 'terms':{},'sums':{},'checks':{},'negative_controls':{},'failures':[]}

for kind in ('H','A'):
 totals={z:s.S(0) for z in (-2,-1,0)}
 for tag in tags:
  if kind=='A' and tag=='H4':
   out['terms']['A_H4']={'raw_product_coefficients':{'-2':'0','-1':'0','0':'0'},'weighted_degree0':'0','reason':'A4 is zero by Jacobi'}
   continue
  g.counter=0;ha,hb,hc,hd=g.nodes(4)
  k,kb=g.scale(x,g.P),g.scale(1-x,g.P)
  r,rb=g.scale(y,g.R),g.scale(1-y,g.R)
  bs,es,vs=plain(g.P,k,kb,g.E,(ha,hb));bt,et,vt=plain(g.R,r,rb,g.F,(hc,hd))
  blocks=bs+bt;edges=es+et;ends=vs+vt;denoms=[];ep1=None
  ep2=eps_spec((hb,hd),(kb,rb)) if kind=='A' else None
  if kind=='H':blocks.append(g.hard_H((hb,hd),kb,rb))
  if tag=='DD':
   ai,bi,ci,di,rho,sigma=g.nodes(6)
   km=g.add(k,g.neg(g.ell));rp=g.add(r,g.ell)
   blocks += [g.gamma_terms((ha,ai,rho),(g.neg(k),km,g.ell)),
              g.gamma_terms((hc,ci,sigma),(g.neg(r),rp,g.neg(g.ell)))]
   edges += [(ai,bi,False),(ci,di,False),(rho,sigma,False)]
   if kind=='H':blocks.append(g.hard_H((bi,di),km,rp))
   else:ep1=eps_spec((bi,di),(km,rp))
   denoms=[inv(g.dotpoly(km,km)),inv(g.dotpoly(rp,rp))]
  elif tag in ('H_r','H_k','T_r','T_k'):
   side=tag[-1];ai,bi,rho,sigma=g.nodes(4)
   if side=='r':
    kh=k;rh=g.add(r,g.ell);q=g.neg(g.ell)
    blocks.append(g.gamma_terms((hc,ai,sigma),(g.neg(r),rh,g.neg(g.ell))))
    ids=(ha,bi,rho);denoms=[inv(g.dotpoly(rh,rh))]
   else:
    kh=g.add(k,g.neg(g.ell));rh=r;q=g.ell
    blocks.append(g.gamma_terms((ha,ai,sigma),(g.neg(k),kh,g.ell)))
    ids=(bi,hc,rho);denoms=[inv(g.dotpoly(kh,kh))]
   edges += [(ai,bi,False),(rho,sigma,False)]
   if tag[0]=='H':
    if kind=='H':blocks.append(g.gamma_terms(ids,(kh,rh,q)))
    else:ep1=eps_spec(ids,[g.add(kh,rh,q)],-1)
   else:
    ii,jj=g.nodes(2);hp=g.add(kh,rh)
    blocks.append(g.gamma_terms((ids[0],ids[1],ii),(kh,rh,g.neg(hp))))
    edges.append((ii,jj,False));denoms.append(inv(g.dotpoly(hp,hp)))
    if kind=='H':blocks.append(g.hard_H((jj,rho),hp,q))
    else:ep1=eps_spec((jj,rho),(hp,q))
  elif tag=='Q4':
   ii,jj,rho,sigma=g.nodes(4);hp=g.add(k,r,g.neg(g.ell))
   blocks.append(quartic_pair(ha,hc,ii,rho));edges += [(ii,jj,False),(rho,sigma,False)]
   if kind=='H':blocks.append(g.hard_H((jj,sigma),hp,g.ell))
   else:ep1=eps_spec((jj,sigma),(hp,g.ell))
   denoms=[inv(g.dotpoly(hp,hp))]
  else:
   rho,sigma=g.nodes(2);blocks.append(quartic_pair(ha,hc,rho,sigma));edges.append((rho,sigma,False))
  if kind=='A':blocks.append(epsilon_pair(ep1,ep2))
  actual,counts=g.evaluate(blocks,edges,ends)
  den={0:s.S(1)}
  for factor in denoms:
   new={}
   for p,dp in den.items():
    for q,dq in factor.items():new[p+q]=new.get(p+q,0)+dp*dq
   den=new
  coeff={z:s.S(0) for z in (-2,-1,0)}
  for n,an in enumerate(actual):
   for p,dp in den.items():
    if n+p in coeff:coeff[n+p]+=an*dp
  coeff={z:s.factor(v) for z,v in coeff.items()}
  for z in totals:totals[z]+=weights[tag]*coeff[z]
  out['terms'][kind+'_'+tag]={'raw_numerator_coefficients':[str(s.factor(z)) for z in actual],
    'raw_product_coefficients':{str(z):str(v) for z,v in coeff.items()},
    'color_phase_symmetry_weight':str(weights[tag]),'weighted_degree0':str(s.factor(weights[tag]*coeff[0])),
    'metric_counts':counts}
  print(kind,tag,'raw=',coeff[0],'weighted=',s.factor(weights[tag]*coeff[0]),flush=True)
 totals={z:s.factor(v) for z,v in totals.items()}
 out['sums'][kind]={str(z):str(v) for z,v in totals.items()}
 out['checks'][kind]={f'complete_degree_{z}_sum_zero':v==0 for z,v in totals.items()}
 if not all(out['checks'][kind].values()):out['failures'].append(kind)
 if kind=='H':
  tad=s.sympify(out['terms']['H_H4']['weighted_degree0'],locals={'x':x,'y':y,'d':d,'EF':s.Symbol('EF')})
  out['negative_controls']['missing_H4']={'residual':str(-tad),'nonzero':tad!=0}
  assert tad!=0
out['elapsed_seconds']=time.time()-START
(BASE/'same_hard_soft_sum.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'sums':out['sums'],'failures':out['failures'],'seconds':out['elapsed_seconds']},indent=2))
if out['failures']:raise SystemExit(1)
