#!/usr/bin/env python3
"""Independent Cartesian component verification of all 20 restricted numerators.
The degree-one coefficient is extracted by an exact-on-degree<=6 stencil,
not by the graph-contraction implementation used in derive_open.py.
"""
import numpy as np, sympy as s, json
from pathlib import Path
from itertools import permutations
root=Path(__file__).resolve().parent
rec=json.loads((root/'open_terms.json').read_text())
sym={n:s.Symbol(n,real=True) for n in ['u','v','x','z','delta','d','h','K2','eK','fK','gK','ef','eg','fg']};sym['I']=s.I
funcs={(r['source'],r['hard']):s.lambdify(list(sym.values())[:-1],s.sympify(r['numerator_1'],locals=sym),'numpy') for r in rec}
maxerr=0.;count=0
for dim in [4,5,6]:
 sig=np.array([1.]+[-1.]*(dim-1));metric=np.diag(sig)
 P=np.zeros(dim);R=P.copy();P[0]=P[-1]=1/np.sqrt(2);R[0]=1/np.sqrt(2);R[-1]=-1/np.sqrt(2)
 dot=lambda a,b:np.dot(a*sig,b)
 def V(p,q,r):
  return np.einsum('ij,k->ijk',metric,p-q)+np.einsum('jk,i->ijk',metric,q-r)+np.einsum('ki,j->ijk',metric,r-p)
 def T(p,q):return dot(p,q)*metric-np.outer(q,p)
 for probe in [0,1,2]:
  k0=np.zeros(dim);e=np.zeros(dim);f=np.zeros(dim);g=np.zeros(dim)
  k0[1:-1]=np.arange(1,dim-1)/(dim+2)
  e[1:-1]=np.array([(-1)**j*(j+2)/(dim+4) for j in range(dim-2)])
  f[1:-1]=np.roll(np.arange(1,dim-1)/(dim+3),probe)
  g[1:-1]=np.array([(-1)**(j+probe)*(j+1+probe)/(dim+5) for j in range(dim-2)])
  if probe==1:e[1]=0
  if probe==2:g[2]=0
  u=.23;v=-.17;x=.63;z=.19;h=.43;delta=.071
  args=[u,v,x,z,delta,dim,h,-dot(k0,k0),dot(e,k0),dot(f,k0),dot(g,k0),dot(e,f),dot(e,g),dot(f,g)]
  def calculate(t):
   p=(x-z)*P+t*(x-z)/x*k0+u*R;q=z*P+t*z/x*k0+(v-u)*R;k=(1-x)*P-t*k0-v*R;r=h*R
   ks=[p,q,k];pairs=[(0,1,2),(1,2,0),(2,0,1)]
   sources=[]
   for I,J,H in pairs:
    Q=ks[I]+ks[J]
    temp=np.einsum('alh,l,lij->aijh',V(P,-Q,-ks[H]),sig,V(Q,-ks[I],-ks[J]))
    order=[0]+[1+[I,J,H].index(j) for j in range(3)]
    sources.append(temp.transpose(order))
   sources.append(1.5*(np.einsum('aj,ik->aijk',metric,metric)-np.einsum('ai,jk->aijk',metric,metric)))
   hards=[V(p,q,r)];hs=[p,q,r]
   for I,J,H in pairs:
    Q=hs[I]+hs[J]
    temp=np.einsum('ijl,l,lh->ijh',V(hs[I],hs[J],-Q),sig,T(Q,hs[H]))
    hards.append(temp.transpose([[I,J,H].index(j) for j in range(3)]))
   gp=metric-np.outer(P,R)-np.outer(R,P)
   Kr=(np.einsum('wj,i->wij',gp,R)/(x-z)-np.einsum('wi,j->wij',gp,R)/z+t*(x-2*z)/(x*z*(x-z))*np.einsum('w,i,j->wij',k0,R,R))
   JW=-x*h*np.einsum('wij,w,wb->ijb',Kr,sig,metric)
   hards.append(JW)
   B=g+t*dot(k0,g)/(1-x)*R
   values={}
   for si,S in enumerate(sources):
    for hi,H in enumerate(hards):
     Hlow=H*sig[:,None,None]*sig[None,:,None]
     values[si,hi]=[1,-.5,-.5,1][si]*np.einsum('a,aijk,ijb,k,b->',e*sig,S,Hlow,B*sig,f*sig)
   return values
  vals={t:calculate(t) for t in [-3,-2,-1,1,2,3]}
  for key,F in funcs.items():
   observed=(45*(vals[1][key]-vals[-1][key])-9*(vals[2][key]-vals[-2][key])+(vals[3][key]-vals[-3][key]))/60
   expected=F(*args)
   err=abs(observed-expected)/max(1,abs(expected))
   maxerr=max(maxerr,float(err));count+=1
   assert err<2e-11,(dim,probe,key,observed,expected,err)
print(json.dumps({'comparisons':count,'dimensions':[4,5,6],'max_normalized_error':maxerr,'tolerance':2e-11},indent=2))
(root/'component_checks.json').write_text(json.dumps({'comparisons':count,'dimensions':[4,5,6],'max_normalized_error':maxerr,'tolerance':2e-11},indent=2)+'\n')
