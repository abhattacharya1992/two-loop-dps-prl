#!/usr/bin/env python3
"""Dimension-symbolic Lorentz-index contraction of full Glauber QCD graphs.

Metrics are edges; vectors terminate index chains. A closed metric cycle
produces d, or 4 if it contains an HV physical metric. The two pseudoscalar
epsilon tensors are replaced by the exact 24-term physical-metric determinant.
This avoids finite-dimensional interpolation and tracks possible d^2 terms.
All momentum invariants and both external polarization contractions are
independent symbols. Only the exact lambda coefficients 0,1,2 are needed.
"""
from pathlib import Path
import argparse,itertools,json,time
from functools import lru_cache
import sympy as s

ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--model',choices=('H','A','both'),default='both')
ap.add_argument('--only',default='',help='e.g. 1-1,1-2,P-1,P-P')
ap.add_argument('--contacts',action='store_true')
ap.add_argument('--longitudinal-weight',type=int,choices=(1,2),default=2,
                help='1 exposes all numerator support that can lead anywhere in the soft-Glauber exponent square')
ap.add_argument('--loop-weight',type=int,choices=(1,2),default=2,
                help='weight of unshifted alpha,beta; 1 is needed before soft pole shifts')
ap.add_argument('--max-degree',type=int,choices=(1,2),default=2,
                help='1 is sufficient for the leading homogeneous-soft contact coefficient')
args=ap.parse_args();OUT=Path(__file__).resolve().parent;START=time.time()
if args.max_degree==1 and not (args.contacts and args.longitudinal_weight==1):
 ap.error('--max-degree 1 is supported for leading soft contacts only')
d,x,y,alpha,beta,a,c=s.symbols('d x y alpha beta a c')
ZERO=s.S(0);ONE=s.S(1)

# Vector basis P,R,K,Q,L,E,F. E and F are arbitrary physical transverse
# parent polarizations. A vector is three lambda coefficients, each a
# seven-component tuple. Invariants use the positive Euclidean sign.
def vec(order,basis,coef=ONE):
 v=[[ZERO]*7 for _ in range(3)];v[order][basis]=s.sympify(coef);return tuple(tuple(z) for z in v)
def add(*vs):return tuple(tuple(s.expand(sum(v[n][j] for v in vs)) for j in range(7)) for n in range(3))
def scale(t,v):return tuple(tuple(s.expand(t*z) for z in row) for row in v)
def neg(v):return scale(-1,v)
P,R=vec(0,0),vec(0,1);E,F=vec(0,5),vec(0,6)
K,Q,L=vec(1,2),vec(1,3),vec(1,4)
ell=add(L,vec(args.longitudinal_weight,0,a),vec(args.longitudinal_weight,1,c))
k=add(scale(x,P),K,vec(args.loop_weight,0,alpha),vec(args.loop_weight,1,beta))
p3=add(scale(x,P),scale(y,R),Q)

def invariant(i,j,physical=False):
 if i>j:i,j=j,i
 if (i,j)==(0,1):return ONE
 if i<2 or j<2:return ZERO
 names=['P','R','K','Q','L','E','F']
 # E,F themselves live in the physical subspace; their contractions with
 # any vector are identical for full and projected metrics.
 suffix='p' if physical and i<5 and j<5 else ''
 return -s.Symbol(names[i]+names[j]+suffix)

@lru_cache(None)
def dotpoly(u,v,physical=False):
 return tuple(s.expand(sum(u[j][i]*v[n-j][h]*invariant(i,h,physical)
      for j in range(n+1) for i in range(7) for h in range(7)
      if u[j][i]!=0 and v[n-j][h]!=0)) for n in range(3))

def poly_times(factors):
 """Exact coefficients through degree two, without expanding higher orders."""
 out=[ONE,ZERO,ZERO]
 for f in factors:
  out=[sum(out[j]*f[n-j] for j in range(n+1)) if n<=args.max_degree else ZERO for n in range(3)]
 return out

counter=0
def nodes(n):
 global counter
 r=list(range(counter,counter+n));counter+=n;return r

# A term is (scalar coefficient polynomial, metric edges, vector endpoints).
def term(coef=1,edges=(),vectors=()):return ((s.sympify(coef),ZERO,ZERO),tuple(edges),tuple(vectors))
def gamma_terms(ids,ps):
 i,j,h=ids;u,v,w=ps
 return [term(edges=[(i,j,False)],vectors=[(h,add(u,neg(v)))]),
         term(edges=[(j,h,False)],vectors=[(i,add(v,neg(w)))]),
         term(edges=[(h,i,False)],vectors=[(j,add(w,neg(u)))])]

def beam(parent,h1,h2,soft,pol,site,hard_ids):
 """Return actual two-cubic radiative splitting graph in ordered Gamma convention."""
 blocks=[];edges=[];ends=[]
 if site in (1,2):
  ep,u,v=nodes(3);a0,b0,rho=nodes(3)
  h=h1 if site==1 else h2;hs=add(h,soft)
  blocks.append(gamma_terms((ep,u,v),(neg(parent),hs,h2) if site==1 else (neg(parent),h1,hs)))
  blocks.append(gamma_terms((a0,b0,rho),(neg(hs),h,soft)))
  edges += [(u if site==1 else v,a0,False),(b0,hard_ids[site-1],False),
            (v if site==1 else u,hard_ids[1 if site==1 else 0],False)]
  ends.append((ep,pol))
 else:
  ep,u,rho=nodes(3);v,a0,b0=nodes(3);par=add(parent,neg(soft))
  blocks.append(gamma_terms((ep,u,rho),(neg(parent),par,soft)))
  blocks.append(gamma_terms((v,a0,b0),(neg(par),h1,h2)))
  edges += [(u,v,False),(a0,hard_ids[0],False),(b0,hard_ids[1],False)]
  ends.append((ep,pol))
 return blocks,edges,ends,rho

def hard_H(ids,u,v):
 i,j=ids
 return [(dotpoly(u,v),((i,j,False),),()),term(-1,vectors=[(i,v),(j,u)])]

def eps_pair(hard1,hard2,ps):
 """epsilon^abcd epsilon^efgh = -det(bar g), exactly in the HV prescription."""
 m,n,r,t=nodes(4);left=list(hard1)+[m,n];right=list(hard2)+[r,t]
 ends=((m,ps[0]),(n,ps[1]),(r,ps[2]),(t,ps[3]))
 out=[]
 for perm in itertools.permutations(range(4)):
  parity=(-1)**sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
  out.append(term(-parity,[(left[i],right[perm[i]],True) for i in range(4)],ends))
 return out

def evaluate(blocks,fixed_edges,fixed_vectors):
 totals=[ZERO,ZERO,ZERO];cycle_max=0;dcycle_max=0;barcycle_max=0;terms=0;nonnull=0
 for selected in itertools.product(*blocks):
  terms+=1;edges=list(fixed_edges);ends=list(fixed_vectors);factors=[]
  for coef,ed,ve in selected:factors.append(coef);edges.extend(ed);ends.extend(ve)
  parent={};hasbar={}
  def find(i):
   parent.setdefault(i,i);hasbar.setdefault(i,False)
   while parent[i]!=i:
    parent[i]=parent[parent[i]];i=parent[i]
   return i
  for i,j,bar in edges:
   u,v=find(i),find(j)
   if u!=v:
    parent[v]=u;hasbar[u]=hasbar[u] or hasbar[v]
   hasbar[find(u)]|=bar
  groups={}
  for i,v in ends:groups.setdefault(find(i),[]).append(v)
  roots={find(i) for i in parent}
  loops=0;dloops=0;barloops=0
  for root in roots:
   ve=groups.get(root,[])
   if len(ve)==0:
    loops+=1
    if hasbar[find(root)]:barloops+=1
    else:dloops+=1
    factors.append((s.Integer(4) if hasbar[find(root)] else d,ZERO,ZERO))
   elif len(ve)==2:factors.append(dotpoly(ve[0],ve[1],hasbar[find(root)]))
   else:raise ArithmeticError(('bad index component',root,len(ve)))
  cycle_max=max(cycle_max,loops);dcycle_max=max(dcycle_max,dloops);barcycle_max=max(barcycle_max,barloops)
  value=poly_times(factors)
  if any(z!=0 for z in value):nonnull+=1
  totals=[totals[n]+value[n] for n in range(3)]
 return [s.expand(z) for z in totals],{'metric_monomials':terms,'nonzero_before_sum':nonnull,'max_free_metric_cycles':cycle_max,
   'max_d_cycles':dcycle_max,'max_physical_rank4_cycles':barcycle_max}

def kin(src,dst):
 ip=int(src==1);jp=int(dst==1)
 par=add(P,neg(ell)) if src=='P' else P
 kh=add(k,scale(-ip,ell));kbh=add(par,neg(k),scale(-int(src==2),ell))
 rh=add(p3,neg(kh));rbh=add(P,R,neg(p3),neg(kbh))
 kv=add(K,scale(x,L)) if src=='P' else K
 uv=add(Q,neg(K),scale(ip-jp,L),scale(-y,L) if dst=='P' else scale(0,L))
 return kh,kbh,rh,rbh,kv,uv

def born(kind,kv,uv):
 f=x*(1-x);h=y*(1-y);v=x+y-2*x*y
 A,B,C=((d-2)*f*h-f-h,v,1-v) if kind=='H' else (2*f*h-f-h+1,v-1,-v)
 # Each transverse Lorentz dot has a minus sign, cancelling in products.
 eu=dotpoly(E,uv)[1];ek=dotpoly(E,kv)[1];fu=dotpoly(F,uv)[1];fk=dotpoly(F,kv)[1]
 ef=dotpoly(E,F)[0];ku=dotpoly(kv,uv,kind=='A')[2]
 return s.expand(4*(A*ek*fu+B*eu*fk+C*ef*ku))

report={'dimension':'symbolic d','AA_prescription':'HV: epsilon pair replaced by physical metric determinant, tr(bar g)=4, full internal metrics retained.',
 'longitudinal_weight':args.longitudinal_weight,'loop_weight':args.loop_weight,'max_degree':args.max_degree,'checks':{},'leading_numerators':{},'lower_coefficients':{},'residuals':{},'contraction_counts':{},'failures':[]}
models=('H','A') if args.model=='both' else (args.model,)
chosen=set(args.only.split(',')) if args.only else None
for src in (() if args.contacts else (1,2,'P')):
 for dst in (1,2,'P'):
  tag=str(src)+'-'+str(dst)
  if chosen and tag not in chosen:continue
  kh,kbh,rh,rbh,kv,uv=kin(src,dst)
  for model in models:
   counter=0;ha,hb,hc,hd=nodes(4)
   bs,es,vs,ss=beam(P,kh,kbh,ell,E,src,(ha,hb))
   bt,et,vt,st=beam(R,rh,rbh,neg(ell),F,dst,(hc,hd))
   blocks=bs+bt
   if model=='H':blocks += [hard_H((ha,hc),kh,rh),hard_H((hb,hd),kbh,rbh)]
   else:blocks += [eps_pair((ha,hc),(hb,hd),(kh,rh,kbh,rbh))]
   actual,counts=evaluate(blocks,es+et+[(ss,st,False)],vs+vt)
   w1=x if src==1 else (1-x if src==2 else 1);w2=y if dst==1 else (1-y if dst==2 else 1)
   pred=4*w1*w2*born(model,kv,uv)
   residual=s.expand(actual[2]-pred);label=model+'_'+tag
   report['checks'][label]=[actual[0]==0,actual[1]==0]+([residual==0] if args.longitudinal_weight==2 else [])
   if not all(report['checks'][label]):report['failures'].append(label)
   report['leading_numerators'][label]=str(s.factor(actual[2]))
   report['lower_coefficients'][label]=[str(s.factor(actual[0])),str(s.factor(actual[1]))]
   report['residuals'][label]=str(s.factor(residual));report['contraction_counts'][label]=counts
   print(label,'done',round(time.time()-START,2),'maxcycles',counts['max_free_metric_cycles'],flush=True)

def plain_beam(parent,h1,h2,pol,hard_ids):
 ep,u,v=nodes(3)
 return [gamma_terms((ep,u,v),(neg(parent),h1,h2))],[(u,hard_ids[0],False),(v,hard_ids[1],False)],[(ep,pol)]

def quartic_beam(pol,cs,hard_ids):
 ep,u,v,rho=nodes(4)
 pairs=[(((ep,v),(u,rho)),((ep,rho),(u,v))),
        (((ep,u),(v,rho)),((ep,rho),(u,v))),
        (((ep,u),(v,rho)),((ep,v),(u,rho)))][cs]
 block=[term(sign,[(a,b,False) for a,b in ps]) for sign,ps in zip((1,-1),pairs)]
 return [block],[(u,hard_ids[0],False),(v,hard_ids[1],False)],[(ep,pol)],rho

def mixed_eps(contact,hard_ids,ps,rho):
 """One A3 and one A2: W_A=-epsilon(sum), T_A=epsilon(k,r)."""
 ha,hb,hc,hd=hard_ids;kh,kbh,rh,rbh=ps
 if contact==1:
  m,n,t=nodes(3);left=[ha,hc,rho,m];right=[hb,hd,n,t]
  ends=[(m,add(kh,rh,neg(ell))),(n,kbh),(t,rbh)]
 else:
  m,n,t=nodes(3);left=[ha,hc,m,n];right=[hb,hd,rho,t]
  ends=[(m,kh),(n,rh),(t,add(kbh,rbh,neg(ell)))]
 out=[]
 for perm in itertools.permutations(range(4)):
  parity=(-1)**sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
  out.append(term(parity,[(left[i],right[perm[i]],True) for i in range(4)],ends))
 return out

if args.contacts:
 for dst in (1,2,'P'):
  for contact in ('S0','S1','S2','H1','H2','T1','T2'):
   for model in models:
    counter=0;ha,hb,hc,hd=nodes(4)
    if contact[0]=='S':
     kh,kbh,rh,rbh,_,_=kin('P',dst)
     bs,es,vs,ss=quartic_beam(E,int(contact[1]),(ha,hb))
     bt,et,vt,st=beam(R,rh,rbh,neg(ell),F,dst,(hc,hd))
     blocks=bs+bt;edges=es+et+[(ss,st,False)];ends=vs+vt
     if model=='H':blocks += [hard_H((ha,hc),kh,rh),hard_H((hb,hd),kbh,rbh)]
     else:blocks += [eps_pair((ha,hc),(hb,hd),(kh,rh,kbh,rbh))]
    else:
     site=int(contact[1]);kh=k;kbh=add(P,neg(k));rh=add(p3,neg(kh),ell if site==1 else scale(0,ell));rbh=add(R,ell,neg(rh))
     bs,es,vs=plain_beam(P,kh,kbh,E,(ha,hb));bt,et,vt,st=beam(R,rh,rbh,neg(ell),F,dst,(hc,hd));ss=nodes(1)[0]
     blocks=bs+bt;edges=es+et+[(ss,st,False)];ends=vs+vt
     if contact[0]=='H':
      if model=='H':
       blocks += [gamma_terms((ha,hc,ss),(kh,rh,neg(ell))),hard_H((hb,hd),kbh,rbh)] if site==1 else [hard_H((ha,hc),kh,rh),gamma_terms((hb,hd,ss),(kbh,rbh,neg(ell)))]
      else:blocks += [mixed_eps(site,(ha,hb,hc,hd),(kh,kbh,rh,rbh),ss)]
     else:
      u,v=nodes(2);hs=add(kh,rh) if site==1 else add(kbh,rbh)
      blocks += [gamma_terms((ha,hc,u),(kh,rh,neg(hs)))] if site==1 else [gamma_terms((hb,hd,u),(kbh,rbh,neg(hs)))]
      edges += [(u,v,False)]
      if model=='H':blocks += [hard_H((v,ss),hs,neg(ell)),hard_H((hb,hd),kbh,rbh)] if site==1 else [hard_H((ha,hc),kh,rh),hard_H((v,ss),hs,neg(ell))]
      else:blocks += [eps_pair((v,ss),(hb,hd),(hs,neg(ell),kbh,rbh))] if site==1 else [eps_pair((ha,hc),(v,ss),(kh,rh,hs,neg(ell)))]
    actual,counts=evaluate(blocks,edges,ends);label=model+'_'+contact+'-'+str(dst)
    report['checks'][label]=[actual[0]==0]+([actual[1]==0] if args.longitudinal_weight==2 else [])
    if not all(report['checks'][label]):report['failures'].append(label)
    report['leading_numerators'][label]=str(s.factor(actual[2])) if args.max_degree==2 else None;report['lower_coefficients'][label]=[str(s.factor(actual[0])),str(s.factor(actual[1]))];report['residuals'][label]=[str(actual[0]),str(actual[1])];report['contraction_counts'][label]=counts
   print(contact+'-'+str(dst),'done',round(time.time()-START,2),flush=True)
report['elapsed_seconds']=time.time()-START
name='abstract_'+('bridge_' if args.longitudinal_weight==1 else 'glauber_')+('contacts_' if args.contacts else '')+args.model+('_all_long' if args.loop_weight==1 else '')+('_degree1' if args.max_degree==1 else '')+('_'+args.only.replace(',','_') if args.only else '')+'.json'
(OUT/name).write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'identities':sum(len(v) for v in report['checks'].values()),'failures':report['failures'],'seconds':report['elapsed_seconds']},indent=2))
if report['failures']:raise SystemExit(1)
