#!/usr/bin/env python3
"""Independent component computation with physical epsilon_0123 only.
Numerators use an exact polynomial ring QQ[u]. Dimensional dependence is
reconstructed from ambient dimensions 4,5,6 and cross-checked at 7.
No on-shell approximation or propagator cancellation is used.
"""
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from itertools import product,permutations
from functools import lru_cache
from pathlib import Path
import pickle,time,argparse
BASE=Path(__file__).resolve().parents[1]; OUT=BASE/'results'
ring_u,U=ring('lam',QQ)
zero=ring_u.zero
cv=lambda a:a if hasattr(a,'ring') else ring_u.from_expr(s.sympify(a))
rat=s.Rational
u,delta,d=s.symbols('u delta d',real=True)
DATA={'x':rat(2,3),'z':rat(1,5),'xh':rat(3,5),'y':rat(2,5),'v':rat(-1,7),'Kx':rat(1,3),'Ky':rat(1,4),'Lx':rat(1,7),'Ly':rat(-1,5),'Qx':rat(1,6),'Qy':rat(1,8)}
@lru_cache(None)
def eps(a,b,c,e):
    if len({a,b,c,e})<4 or max(a,b,c,e)>3:return 0
    seq=[a,b,c,e];return (-1)**sum(seq[i]>seq[j] for i in range(4) for j in range(i+1,4))

def calculate(N,mode='H',aligned=False,ei=1,fi=1,evanescent=False,swap12=False):
    xh,y=DATA['xh'],DATA['y']
    x=cv(xh)+U**2*cv(rat(2,7));z=U**2*cv(rat(3,8));v=U**2*cv(rat(-2,9))
    sg=[1]+[-1]*(N-1)
    g=lambda a,b:sg[a] if a==b else 0
    vec=lambda *a:[cv(t) for t in a]+[zero]*(N-len(a))
    P=vec(1,0,0,1); R=vec(rat(1,2),0,0,rat(-1,2))
    K=vec(0,U*cv(DATA['Kx']),U*cv(DATA['Ky']),0)
    L=vec(0,U*cv(DATA['Lx']),U*cv(DATA['Ly']),0) if not aligned else [cv(z/x)*t for t in K]
    Q=vec(0,U*cv(DATA['Qx']),U*cv(DATA['Qy']),0)
    if evanescent:
      assert N>=5
      K[4]=U*cv(rat(1,11));L[4]=U*cv(rat(-1,13)) if not aligned else cv(z/x*rat(1,11))
    add=lambda *aa:[sum((a[i] for a in aa),zero) for i in range(N)]
    mul=lambda c,a:[cv(c)*t if not hasattr(c,'ring') else c*t for t in a]
    neg=lambda a:[-t for t in a]
    sub=lambda a,b:add(a,neg(b))
    dot=lambda a,b:sum((sg[i]*a[i]*b[i] for i in range(N)),zero)
    k1=add(mul(x-z,P),sub(K,L),mul(U**2*cv(rat(7,13)),R))
    k2=add(mul(z,P),L,mul(cv(v)-U**2*cv(rat(7,13)),R))
    k3=add(mul(1-x,P),neg(K),mul(-v,R))
    m=add(mul(xh-x,P),sub(Q,K),mul(y-v,R))
    n=add(mul(x-xh,P),sub(K,Q),mul(1-y+v,R))
    if swap12:k1,k2=k2,k1
    ks=[k1,k2,k3]; pairs=[(0,1,2),(1,2,0),(2,0,1)]
    def V(p,q,r,a,b,c):
        return g(a,b)*(p[c]-q[c])+g(b,c)*(q[a]-r[a])+g(c,a)*(r[b]-p[b])
    def T(p,q,a,b):return g(a,b)*dot(p,q)-p[b]*q[a]
    def E(p,q,a,b):return sum((eps(a,b,i,j)*sg[i]*sg[j]*p[i]*q[j] for i in range(4) for j in range(4)),zero)
    def U3(p,q,r,a,b,c):return sum((eps(a,b,c,i)*sg[i]*(p[i]+q[i]+r[i]) for i in range(4)),zero)
    op=lambda p,q,a,b:T(p,q,a,b) if mode=='H' else E(p,q,a,b)
    source=[];source_den=[]
    for I,J,H in pairs:
      q=add(ks[I],ks[J]); arr={}
      for inds in product(range(N),repeat=3):
        val=sum((sg[t]*sg[ei]*V(P,neg(q),neg(ks[H]),ei,t,inds[H])*V(q,neg(ks[I]),neg(ks[J]),t,inds[I],inds[J]) for t in range(N)),zero)
        if val:arr[inds]=val
      source.append(arr);source_den.append(dot(q,q).as_expr()+s.I*delta)
    source.append({inds:cv(rat(3,2)*(int(inds[1]==ei)*g(inds[0],inds[2])-int(inds[0]==ei)*g(inds[1],inds[2]))) for inds in product(range(N),repeat=3) if (int(inds[1]==ei)*g(inds[0],inds[2])-int(inds[0]==ei)*g(inds[1],inds[2]))})
    source_den.append(s.Integer(1))
    hks=[k1,k2,m];hard=[];hard_den=[]
    h0={}
    for ids in product(range(N),repeat=3):
      val=V(k1,k2,m,*ids) if mode=='H' else U3(k1,k2,m,*ids)
      if val:h0[ids]=val
    hard.append(h0);hard_den.append(s.Integer(1))
    for I,J,H in pairs:
      q=add(hks[I],hks[J]);arr={}
      for ids in product(range(N),repeat=3):
        val=sum((sg[t]*V(hks[I],hks[J],neg(q),ids[I],ids[J],t)*op(q,hks[H],t,ids[H]) for t in range(N)),zero)
        if mode=='A':val=-val
        if val:arr[ids]=val
      hard.append(arr);hard_den.append(dot(q,q).as_expr()+s.I*delta)
    W={}
    for ro,be in product(range(N),repeat=2):
      val=sum((sg[ga]*op(k3,n,ro,ga)*sg[fi]*V(R,neg(m),neg(n),fi,be,ga) for ga in range(N)),zero)
      if val:W[(ro,be)]=val
    base=s.prod(dot(k,k).as_expr()+s.I*delta for k in (k1,k2,k3,m,n))
    records=[];weights=[1,rat(-1,2),rat(-1,2),1]
    for si,S in enumerate(source):
      for hi,H in enumerate(hard):
        val=zero
        for (mu,nu,ro),sv in S.items():
          for be in range(N):
            hv=H.get((mu,nu,be),zero);wv=W.get((ro,be),zero)
            if hv and wv:val+=sg[mu]*sg[nu]*sg[ro]*sg[be]*sv*hv*wv
        nn=weights[si]*val.as_expr()
        records.append({'source':si,'hard':hi,'numerator':nn,'source_den':source_den[si],'hard_den':hard_den[hi],'denominator':base*source_den[si]*hard_den[hi]})
    return {'mode':mode,'dimension':N,'aligned':aligned,'ei':ei,'fi':fi,'data':records,'base_den':base,'kinematics':dict(DATA),'evanescent':evanescent}


if __name__=='__main__':
    tic=time.time()
    for N,ei,fi,ev in [(4,1,1,False),(5,1,2,True),(6,1,1,True),(7,2,1,True)]:
      result=calculate(N,mode='A',ei=ei,fi=fi,evanescent=ev)
      with open(OUT/f'endpoint_components_d{N}_pol{ei}{fi}_ev{int(ev)}.pkl','wb') as fh:pickle.dump(result,fh)
      print('fresh A tensor components d',N,'pol',ei,fi,'ev',ev,'elapsed',round(time.time()-tic,2),flush=True)
