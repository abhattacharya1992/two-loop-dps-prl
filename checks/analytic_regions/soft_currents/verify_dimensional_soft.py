#!/usr/bin/env python3
"""Dimension-symbolic soft-region contractions for the HH and AA graphs.
Metric network algorithm: d-dimensional metric chains and four-dimensional
Levi-Civita tensors in the HV prescription. The two epsilon tensors in AA
are paired into their 24-term determinant. Loop transverse momenta carry
independent evanescent Gram entries. No evaluation at chosen dimensions.
Imports only graph topology, colour contraction and rational-sum routine
from verify_full_soft. Checks LP coefficient as a polynomial in d.
Does not calculate the evanescent-operator conversion of the full AA amplitude.
"""
from collections import defaultdict,Counter
from functools import lru_cache
import argparse,itertools as it,time,json
from sympy import QQ
from sympy.polys.rings import ring
from verify_full_soft import Graph,SUB1,SUB2,SPL1,SPL2,sub
R,t,x,y,A,B,kx,ky,qx,qy,lp,lm,lx,ly,dx,dy,D,kk,kl,ll=ring('t,x,y,A,B,kx,ky,qx,qy,lp,lm,lx,ly,dx,dy,D,kk,kl,ll',QQ)
C,*_=ring('x,y,A,B,kx,ky,qx,qy,lp,lm,lx,ly,dx,dy,D,kk,kl,ll',QQ)
Z=R.zero; O=R.one
# Basis p,n,e1,e2 and two formal evanescent vectors Kh,Lh.
BAS=tuple(tuple(O if i==j else Z for i in range(6)) for j in range(6))
p,n,e1,e2,Kh,Lh=BAS
G4={(0,1):O,(1,0):O,(2,2):-O,(3,3):-O}
G={**G4,(4,4):kk,(4,5):kl,(5,4):kl,(5,5):ll}
def add(*vec):return tuple(sum(v[i] for v in vec) for i in range(6))
def mul(c,v):return tuple(c*a for a in v)
def dot(u,v,bar=False):return sum(g*u[i]*v[j] for (i,j),g in (G4 if bar else G).items())
def trunc(w,maxd):return R.from_dict({m:c for m,c in w.items() if m[0]<=maxd})
def coeff(w,i):return C.from_dict({m[1:]:c for m,c in w.items() if m[0]==i})
def val(w):return min(m[0] for m in w)
PERM=tuple((q,(-1)**sum(q[i]>q[j] for i in range(4) for j in range(i+1,4))) for q in it.permutations(range(4)))

def rational_sum(items):
    common=Counter();terms=[]
    for sg,(num,dens) in items:
        if not num:continue
        c=QQ(sg);f=Counter()
        for d in dens:
            u,ff=d.factor_list();c/=u
            for h,m in ff:f[tuple(sorted(h.items()))]+=m
        common|=f;terms.append((c*num,f))
    out=C.zero
    for n,f in terms:
        for h,m in (common-f).items():n*=C.from_dict(dict(h))**m
        out+=n
    return out

def momenta(graph,cp,cm,sc):
    ep,em,et=sc
    L=(t**ep*lp,t**em*lm,t**et*lx,t**et*ly,Z,t**et)
    K=(x+cp*L[0]+t**2*A,t**2*B+cm*L[1],t*kx,t*ky,t,Z)
    V=(x+t**2*dx,y+t**2*dy,t*qx,t*qy,Z,Z)
    base=[K,L,p,n,V]
    return {name:add(*[mul(c,v) for c,v in zip(co,base) if c]) for name,co in graph.lines.items()}

# Every term is (scalar, metric edges (u,v,is_bar), vector endpoints (u,v), eps slot tuples).
# The tensor monomials are generated directly from the Feynman rules.
def vert_terms(kind,model,info,slots,ps,extra):
    def T(s=O,edges=(),vecs=(),eps=()):return (s,tuple(edges),tuple(vecs),tuple(eps))
    a,b=slots[:2];k,r=ps[:2]
    def hard2():
        if model=='H':return [T(dot(k,r),[(a,b,False)]),T(-O,vecs=[(a,r),(b,k)])]
        i,j=extra[:2];return [T(vecs=[(i,k),(j,r)],eps=[(i,a,j,b)])]
    if kind=='eff2':return hard2()
    if kind=='EIK':
        z=slots[2];v=k if info=='k' else r
        return [(-2*s,edges,vecs+((z,v),),ep) for s,edges,vecs,ep in hard2()]
    if kind=='g3' or kind=='eff3' and model=='H':
        c=slots[2];l=ps[2]
        return [T(edges=[(a,b,False)],vecs=[(c,add(k,mul(-1,r)))]),T(edges=[(b,c,False)],vecs=[(a,add(r,mul(-1,l)))]),T(edges=[(c,a,False)],vecs=[(b,add(l,mul(-1,k)))])]
    if kind=='eff3' and model=='A':
        c=slots[2];i=extra[0]
        return [T(-O,vecs=[(i,add(*ps))],eps=[(i,a,b,c)])]
    if kind=='g4':
        c,d=slots[2:];j=info
        P=((a,c,b,d),(a,b,c,d),(a,b,c,d))[j]
        M=((a,d,b,c),(a,d,b,c),(a,c,b,d))[j]
        return [T(edges=[(P[0],P[1],False),(P[2],P[3],False)]),T(-O,edges=[(M[0],M[1],False),(M[2],M[3],False)])]
    raise ValueError(kind)

def network(nnodes,edges,vecs,epss):
    # Each component is a metric chain connecting two vector insertions,
    # or a closed trace. A barred edge forces the entire chain into 4D.
    if epss:
        assert len(epss)==2
        a,b=epss
        for perm,sg in PERM:
            yield -sg,edges+tuple((a[i],b[perm[i]],True) for i in range(4)),vecs
    else:yield 1,edges,vecs

def contract(nnodes,edges,vecs,epss,limit,dcache):
    ret=Z
    for sg,ed,vs in network(nnodes,edges,vecs,epss):
        # Union-find also works for closed metric loops including 2-cycles.
        parent=list(range(nnodes));bar=[False]*nnodes;active=set()
        def root(i):
            while parent[i]!=i:i=parent[i]
            return i
        for i,j,h in ed:
            active.update((i,j));ri,rj=root(i),root(j)
            if ri!=rj:parent[rj]=ri;bar[ri]=bar[ri] or bar[rj] or h
            else:bar[ri]|=h
        ends=defaultdict(list)
        for i,v in vs:active.add(i);ends[root(i)].append(v)
        z=R(sg)
        for i in {root(j) for j in active}:
            v=ends[i];h=bar[i]
            if not v:z*=4 if h else D
            else:
                assert len(v)==2,(len(v),edges,vecs,epss)
                # tuple polynomial keys are unhashable; cache by sorted items
                # here the direct dot is cheap, no large expanded rational.
                z=trunc(z*dot(*v,bar=h),limit)
            if not z:break
        ret+=z
    return ret

def evaluate(graph,model,cp,cm,sc,pol):
    mom=momenta(graph,cp,cm,sc)
    den=[dot(v,v) for v in mom.values()]
    for kind,slots,info in graph.vertices:
        if kind=='EIK':
            v=mom[slots[0 if info=='k' else 1][0]];l=mom['soft'];l=l if slots[2][1]=='h' else mul(-1,l)
            den.append(2*dot(v,l))
    ds=[val(v) for v in den];limit=sum(ds)-(6+sc[0]+sc[1]+2*sc[2]);d0=[coeff(v,w) for v,w in zip(den,ds)]
    if limit<0:return C.zero,[]
    assert limit<=4,(graph.name,limit)
    ext={'P1':p,'P2':n};extpol={'P1':BAS[pol[0]],'P2':BAS[pol[1]]}
    g4=[i for i,(k,_,_) in enumerate(graph.vertices) if k=='g4']
    total=Z
    for ch in it.product(range(3),repeat=len(g4)):
        choices=dict(zip(g4,ch));colour=graph.colour(choices)
        if not colour:continue
        ids={};idx=0;vecs=[];terms=[];edges=[]
        for i,(kind,slots,info) in enumerate(graph.vertices):
            si=[];ps=[]
            for lab,end in slots:
                si.append(idx);ids[(lab,end)]=idx;idx+=1
                if end=='ext':ps.append(ext[lab]);vecs.append((si[-1],extpol[lab]))
                else:ps.append(mom[lab] if end=='h' else mul(-1,mom[lab]))
            extras=(idx,idx+1);idx+=2
            terms.append(vert_terms(kind,model,choices[i] if kind=='g4' else info,si,ps,extras))
        for lab in mom:edges.append((ids[(lab,'t')],ids[(lab,'h')],False))
        for monom in it.product(*terms):
            s=O;ed=list(edges);vs=list(vecs);ep=[]
            for a,b,c,d in monom:
                s=trunc(s*a,limit);ed.extend(b);vs.extend(c);ep.extend(d)
                if not s:break
            if not s:continue
            total+=colour*trunc(s*contract(idx,tuple(ed),tuple(vs),tuple(ep),limit,{}),limit)
    assert all(m[0]>=limit for m in total),(graph.name,'superleading',limit,total)
    return coeff(total,limit),d0

def run(args):
    cases=0;cache={};start=time.time();negative=0
    scs={'soft':(1,1,1),'glauber':(2,2,1),'ultrasoft':(2,2,2),'hybrid12':(1,2,1),'hybrid21':(2,1,1)}
    def ev(g,m,cp,cm,sc,pol):
        key=(g.name,m,cp,cm,sc,pol)
        if key not in cache:cache[key]=evaluate(g,m,cp,cm,sc,pol)
        return cache[key]
    for scale in args.scaling:
        sc=scs[scale]
        for m in args.model:
            for S,sites,other in [(1,SUB1,SUB2),(2,SUB2,SUB1)]:
                for src in (*other,*SPL1,*SPL2):
                    if args.src and src not in args.src:continue
                    cp=-1 if S==1 else (1 if sub(src)==1 else 0)
                    rout=[(cp,0)]
                    if src in SPL1:rout.append((cp,-1))
                    elif src in SPL2:rout.append((cp+1,0))
                    for cp,cm in rout:
                        for pol in ([(2,2)] if args.quick else it.product((2,3),repeat=2)):
                            vals=[ev(Graph(src,dst),m,cp,cm,sc,pol) for dst in sites]
                            if scale=='soft':
                                eik=[ev(Graph(src,dst,**({'eik1':w} if S==1 else {'eik2':w})),m,cp,cm,sc,pol) for dst,w in zip(sites[:2],('k','r'))]
                                rem=rational_sum([(1,v) for v in vals]+[(-1,v) for v in eik]);assert not rem,(scale,m,S,src,cp,cm,pol,rem)
                                if vals[2][0]:
                                    bad=rational_sum([(1,v) for i,v in enumerate(vals) if i!=2]+[(-1,v) for v in eik]);assert bad
                                    negative+=1
                            else:
                                assert all(not vals[i][0] for i,dst in enumerate(sites) if src.startswith(('H','T')) or dst.startswith(('H','T'))),(scale,m,S,src,cp,cm,pol)
                            cases+=1
                        print('completed',scale,m,S,src,cp,cm,'cases',cases,'seconds',round(time.time()-start,2),flush=True)
    out={'cases':cases,'unique_integrands':len(cache),'missing_contact_controls':negative,'failures':0,'scope':'symbolic d, HV epsilon tensors, generic homogeneous integrands; no integrated overlap closure'}
    print(json.dumps(out),flush=True)
    if args.output:open(args.output,'w').write(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--quick',action='store_true');cli.add_argument('--model',nargs='+',default=['H','A']);cli.add_argument('--scaling',nargs='+',default=['soft']);cli.add_argument('--src',nargs='+');cli.add_argument('--output');run(cli.parse_args())
