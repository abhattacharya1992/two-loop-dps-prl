#!/usr/bin/env python3
"""Independent Cartesian verification of fresh general scalar numerators."""
from pathlib import Path
import sys,pickle,json
import numpy as np
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'regenerated/source'))
import exact_scalar as a
raw=pickle.loads((ROOT/'regenerated/results/scalar_exact.pkl').read_bytes())
symbols=raw['symbols']; data=raw['data']
functions=[s.lambdify(symbols,r['numerator'],'numpy',cse=True) for r in data]
maximum=0.;count=0
for d in [4,5,6]:
 for case in [0,1]:
  sig=np.array([1.]+[-1.]*(d-1));g=np.diag(sig)
  P=np.zeros(d);R=np.zeros(d);P[0]=P[-1]=1/np.sqrt(2);R[0]=1/np.sqrt(2);R[-1]=-1/np.sqrt(2)
  K=np.zeros(d);L=np.zeros(d);q=np.zeros(d);e=np.zeros(d);f=np.zeros(d)
  for j in range(1,d-1):
   K[j]=(-1)**j*(j+1)/(7+d);L[j]=(j+2)/(11+d);q[j]=(-1)**(j+1)*(j+1)/(13+d)
   e[j]=(j+case)/(d+1);f[j]=(-1)**(j+case)*(j+2)/(d+2)
  if case: L=.19/.63*K
  dot=lambda p,q:np.dot(p*sig,q)
  def V(p,q,r):return np.einsum('ij,k->ijk',g,p-q)+np.einsum('jk,i->ijk',g,q-r)+np.einsum('ki,j->ijk',g,r-p)
  def T(p,q):return dot(p,q)*g-np.outer(q,p)
  u=.23;v=-.17;x=.63;z=.19;h=.47;y=.41;delta=.071
  p=(x-z)*P+K-L+u*R;l=z*P+L+(v-u)*R;k=(1-x)*P-K-v*R
  m=(h-x)*P+q-K+(y-v)*R;n=(x-h)*P-q+K+(1-y+v)*R
  ks=[p,l,k];pairs=[(0,1,2),(1,2,0),(2,0,1)];sources=[];hards=[V(p,l,m)]
  for I,J,H in pairs:
   Q=ks[I]+ks[J]
   temp=np.einsum('alh,l,lij->aijh',V(P,-Q,-ks[H]),sig,V(Q,-ks[I],-ks[J]))
   sources.append(temp.transpose([0]+[1+[I,J,H].index(j) for j in range(3)]))
  sources.append(1.5*(np.einsum('aj,ik->aijk',g,g)-np.einsum('ai,jk->aijk',g,g)))
  hs=[p,l,m]
  for I,J,H in pairs:
   Q=hs[I]+hs[J]
   temp=np.einsum('ijl,l,lh->ijh',V(hs[I],hs[J],-Q),sig,T(Q,hs[H]))
   hards.append(temp.transpose([[I,J,H].index(j) for j in range(3)]))
  W=np.einsum('kc,c,Abc,A->kb',T(k,n),sig,V(R,-m,-n),f*sig)
  values={a.u:u,a.v:v,a.x:x,a.z:z,a.xh:h,a.y:y,a.delta:delta,a.d:d,
   a.K2:-dot(K,K),a.L2:-dot(L,L),a.Q2:-dot(q,q),a.KL:-dot(K,L),a.KQ:-dot(K,q),a.LQ:-dot(L,q),
   a.eK:dot(e,K),a.eL:dot(e,L),a.eQ:dot(e,q),a.fK:dot(f,K),a.fL:dot(f,L),a.fQ:dot(f,q),a.ef:dot(e,f)}
  for record,fun in zip(data,functions):
   si,hi=record['source'],record['hard']
   direct=[1,-.5,-.5,1][si]*np.einsum('a,aijk,i,j,k,b,ijb,kb->',e*sig,sources[si],sig,sig,sig,sig,hards[hi],W)
   abstract=fun(*[values[sy] for sy in symbols])
   err=abs(direct-abstract)/max(1,abs(direct),abs(abstract));maximum=max(maximum,float(err));count+=1
   assert err<2e-11,(d,case,si,hi,direct,abstract,err)
out={'status':'PASS','comparisons':count,'dimensions':[4,5,6],'generic_and_aligned':True,'maximum_normalized_error':maximum,'tolerance':2e-11}
(ROOT/'outputs/general_components.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
