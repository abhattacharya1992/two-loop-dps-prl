#!/usr/bin/env python3
"""Massless quark-box soft attachments, d-dimensional Clifford algebra.
Vector currents with arbitrary physical (4D) external polarizations. The
nonorthogonal Clifford basis has two independent evanescent Gram vectors;
trace normalization tr(1)=4. No gamma5 trace is evaluated. All comparisons
are local leading-region integrand identities in Feynman gauge.
"""
import itertools as it, argparse, json,time
from functools import lru_cache
from collections import defaultdict
from verify_dimensional_soft import R,C,Z,O,D,BAS,p,n,e1,e2,G,dot,mul,add,trunc,coeff,val,momenta,rational_sum
from verify_full_soft import Graph,sub

# Exterior grade basis, not ordered Clifford monomials. Left multiplication
# by v is wedge(v)+interior(v) with the nonorthogonal metric.
@lru_cache(None)
def act(i,mask):
    js=[j for j in range(6) if mask>>j&1];out=[]
    if not mask>>i&1:out.append((mask|(1<<i),(-1)**sum(j<i for j in js)*O))
    for pos,j in enumerate(js):
        g=G.get((i,j),Z)
        if g:out.append((mask^(1<<j),(-1)**pos*g))
    return out

def left(v,X,limit):
    out=defaultdict(lambda:Z)
    for i,a in enumerate(v):
        if not a:continue
        for mask,b in X.items():
            w=trunc(a*b,limit)
            if not w:continue
            for m,c in act(i,mask):out[m]+=trunc(c*w,limit)
    return {m:c for m,c in out.items() if c}
def cliff(vs,lim):
    X={0:O}
    for v in reversed(vs):X=left(v,X,lim)
    return X

def trace(vs,lim):return 4*cliff(vs,lim).get(0,Z)

def contracted(seq,lim):
    """Two open gamma insertions (None), contracted with d-dimensional g.
    Cyclically order trace as gamma^mu X gamma_mu Y. On exterior grade j,
    gamma^mu X_j gamma_mu=(-1)^j(d-2j) X_j. Contract exterior blades by
    successive Clifford multiplication; scalar inner product uses Gram minors.
    """
    inds=[i for i,v in enumerate(seq) if v is None];assert len(inds)==2
    i,j=inds;A=cliff(seq[i+1:j],lim);B=cliff(seq[j+1:]+seq[:i],lim)
    out=Z
    for a,v in A.items():
        for b,w in B.items():
            if a.bit_count()!=b.bit_count():continue
            z=blade_inner(a,b)
            if z:out+=trunc(4*(-1)**a.bit_count()*(D-2*a.bit_count())*z*v*w,lim)
    return out

@lru_cache(None)
def blade_inner(a,b):
    # Scalar part of the Clifford product of antisymmetrized blades.
    aa=[i for i in range(6) if a>>i&1];bb=[i for i in range(6) if b>>i&1]
    k=len(aa);assert len(bb)==k
    out=Z
    for pp in it.permutations(range(k)):
        c=O
        for i,j in enumerate(pp):c*=G.get((aa[i],bb[j]),Z)
        if c:out+=(-1)**sum(pp[i]>pp[j] for i in range(k) for j in range(i+1,k))*c
    return (-1)**(k*(k-1)//2)*out

# In the oriented fermion loop the k and rb propagators carry positive
# momenta; r and kb carry negative momenta. The sign of the eikonal
# numerator is the fermion-flow sign, not the exchanged momentum sign.
FORWARD={'k':True,'r':False,'rb':True,'kb':False}
def graphseq(g,mom,pol,zz,eik=None):
    # None labels open exchanged gluon gamma indices (and a parent-gluon
    # gamma at the splitting if the soft gluon attaches to an external leg).
    seq=[];where={};vecs=[]; ext={'a1':BAS[pol[0]],'a2':BAS[pol[1]],'H1':BAS[zz[0]],'H2':BAS[zz[1]]}
    legs={s for s in (g.src,g.dst) if s.startswith('leg')}
    for vertex,line in [('a1','k'),('H1','r'),('a2','rb'),('H2','kb')]:
        leg='leg'+vertex[-1] if vertex.startswith('a') else ''
        if leg in legs:where[leg]=len(seq);seq.append(None)
        else:seq.append(ext[vertex])
        sign=1 if FORWARD[line] else -1
        up=mul(sign,mom[line+'up']);dn=mul(sign,mom.get(line+'dn',mom[line+'up']))
        if line not in (g.src,g.dst):seq.append(up)
        elif line==eik:
            # Removed downstream propagator, replaced its denominator by
            # 2 k.l. The numerator multiplying the remaining propagator is
            # 2 times the *oriented* up momentum.
            seq.append(up);where[line]=None;vecs.append((line,mul(2,up)))
        else:
            q1,q2=(up,dn) if FORWARD[line] else (dn,up)
            seq.append(q1);where[line]=len(seq);seq.append(None);seq.append(q2)
    return seq,where,dict(vecs)

def subst(seq,where,rep):
    out=list(seq)
    for site,v in rep.items():out[where[site]]=v
    return out

def numerator(g,mom,pol,zz,eik,lim):
    seq,where,vs=graphseq(g,mom,pol,zz,eik)
    legs=[s for s in (g.src,g.dst) if s.startswith('leg')]
    if not legs:
        if eik is None:return contracted(seq,lim)
        src=next(s for s in (g.src,g.dst) if s!=eik)
        return trace(subst(seq,where,{src:vs[eik]}),lim)
    assert len(legs)==1,'two-parent graph outside this soft-attachment audit'
    leg=legs[0];other=next(s for s in (g.src,g.dst) if s!=leg)
    P=p if leg=='leg1' else n;E=BAS[pol[int(leg[-1])-1]]
    # 3g vertex with slots (external, soft, inward parent), all incoming.
    L=mom['soft'];L=L if leg==g.dst else mul(-1,L);Q=mul(-1,mom[leg+'in'])
    assert add(P,L,Q)==tuple(Z for _ in range(6))
    # V(E,soft,inner)= E.soft*(P-L).inner + soft.inner*(L-Q).E
    #                  + inner.E*(Q-P).soft.
    if eik is None:
        a=trace(subst(seq,where,{leg:add(P,mul(-1,L)),other:E}),lim)
        b=trunc(dot(add(L,mul(-1,Q)),E)*contracted(seq,lim),lim)
        c=trace(subst(seq,where,{leg:E,other:add(Q,mul(-1,P))}),lim)
    else:
        v=vs[eik]
        a=trunc(dot(E,v)*trace(subst(seq,where,{leg:add(P,mul(-1,L))}),lim),lim)
        b=trunc(dot(add(L,mul(-1,Q)),E)*trace(subst(seq,where,{leg:v}),lim),lim)
        c=trunc(dot(add(Q,mul(-1,P)),v)*trace(subst(seq,where,{leg:E}),lim),lim)
    return a+b+c

def evaluate(g,cp,cm,pol,zz,eik=None):
    sc=(1,1,1);mom=momenta(g,cp,cm,sc)
    den=[]
    for name,v in mom.items():
        if name==str(eik)+'dn':
            L=mom['soft'];L=L if eik==g.dst else mul(-1,L)
            den.append(2*dot(mom[eik+'up'],L))
        else:den.append(dot(v,v))
    ds=[val(v) for v in den];lim=sum(ds)-10
    if lim<0:return C.zero,[]
    num=numerator(g,mom,pol,zz,eik,lim)
    # A lower numerator order requires treating the subleading denominator
    # expansion. Reject, rather than discard it.
    assert all(m[0]>=lim for m in num),(g.name,cp,cm,pol,zz,eik,'superleading',lim,str(num)[:200])
    return coeff(num,lim),[coeff(v,w) for v,w in zip(den,ds)]

def main(args):
    ncase=nonzero=control=0;fail=[];start=time.time()
    pols=[(2,2)] if args.quick else list(it.product((2,3),repeat=2))
    zzs=[(2,2)] if args.quick else list(it.product(range(4),repeat=2))
    # Compare each quark-line attachment with its eikonal counterpart,
    # with the same routing and colour factor. If this holds termwise,
    # no relative graph colour factors are needed for the difference.
    for S,sites,other in [(1,('k','r'),('kb','rb')),(2,('kb','rb'),('k','r'))]:
        for src in (*other,'leg1','leg2'):
            cp=-1 if S==1 else int(sub(src)==1);rout=[(cp,0)]
            if src=='leg1':rout.append((cp,-1))
            if src=='leg2':rout.append((cp+1,0))
            for cp,cm in rout:
                for dst in sites:
                    g=Graph(src,dst)
                    for pol,zz in it.product(pols,zzs):
                        v=evaluate(g,cp,cm,pol,zz);e=evaluate(g,cp,cm,pol,zz,dst)
                        r=rational_sum([(1,v),(-1,e)])
                        ncase+=1;nonzero+=bool(v[0])
                        if v[0] or e[0]:
                            # In every nontrivial comparison the leading causal
                            # denominators and complete numerators agree termwise.
                            assert v[0]==e[0] and v[1]==e[1],(g.name,cp,cm,pol,zz,'causal mismatch')
                            assert rational_sum([(1,v),(1,e)]) # reverse eikonal sign control
                            control+=1
                        if r:
                            fail.append([src,dst,cp,cm,pol,zz,str(r)[:200]])
                            print('FAIL',fail[-1],flush=True)
                    print(src,dst,cp,cm,ncase,'cases',len(fail),'failures',round(time.time()-start,1),'sec',flush=True)
    out={'cases':ncase,'nonzero_full_numerators':nonzero,'termwise_causal_matches':control,'wrong_sign_controls':control,'failures':fail,'scope':'symbolic d, vector currents, generic homogeneous soft region; no global overlap closure'}
    print(json.dumps(out),flush=True)
    if args.output:open(args.output,'w').write(json.dumps(out,indent=2)+'\n')
    assert not fail,fail[:3]
if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--quick',action='store_true');cli.add_argument('--output');main(cli.parse_args())
