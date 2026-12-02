#!/usr/bin/env python3
"""Symbolic leading-power soft attachment sums in Feynman gauge.
Uses the published routing/vertex ordering of checks/graph_checks/item2/diagrams.py,
but an independent sparse light-cone tensor contraction over QQ[lambda, symbols].
All momenta including longitudinal O(lambda^2) variations are symbolic.
This checks *homogeneous region integrands*, not integrated region completeness.
"""
import itertools as it
import argparse, json, time
from collections import defaultdict
from sympy import QQ
from sympy.polys.rings import ring
from collections import Counter

R,*sym=ring('t,x,y,A,B,kx,ky,qx,qy,lp,lm,lx,ly,dx,dy', QQ)
t,x,y,A,B,kx,ky,qx,qy,lp,lm,lx,ly,dx,dy=sym
C,*fsym=ring('x,y,A,B,kx,ky,qx,qy,lp,lm,lx,ly,dx,dy', QQ)
Z=R.zero; ONE=R.one
# p.n=1; contravariant coordinates; soft virtuality 2 lp lm - lx^2-ly^2.
G={(0,1):1,(1,0):1,(2,2):-1,(3,3):-1}
partner=[1,0,2,3]; sign=[1,1,-1,-1]
BAS=[tuple(ONE if i==j else Z for i in range(4)) for j in range(4)]
p,n,e1,e2=BAS

def trunc(p,maxd):
    return R.from_dict({m:c for m,c in p.items() if m[0]<=maxd})
def coeff(p,j):
    return C.from_dict({m[1:]:c for m,c in p.items() if m[0]==j})
def add(*vec):return tuple(sum(v[i] for v in vec) for i in range(4))
def mul(a,v):return tuple(a*b for b in v)
def dot(u,v):return sum(g*u[i]*v[j] for (i,j),g in G.items())
def eps(*vec):
    out=Z
    for pp,sgn in EPS.items():
        z=R(sgn)
        for j in range(4):z*=vec[j][pp[j]]
        out+=z
    return out
EPS={pp:(-1)**sum(pp[i]>pp[j] for i in range(len(pp)) for j in range(i+1,len(pp))) for pp in it.permutations(range(4))}
F3={pp:(-1)**sum(pp[i]>pp[j] for i in range(3) for j in range(i+1,3)) for pp in it.permutations(range(3))}

def v3(k,r,l,u,v,z):
    return dot(u,v)*dot(add(k,mul(-1,r)),z)+dot(v,z)*dot(add(r,mul(-1,l)),u)+dot(z,u)*dot(add(l,mul(-1,k)),v)
def v2(m,k,r,u,v):
    if m=='H':return dot(k,r)*dot(u,v)-dot(u,r)*dot(v,k)
    return eps(k,u,r,v)
def v4(u,v,w,z,j):
    if j==0:return dot(u,w)*dot(v,z)-dot(u,z)*dot(v,w)
    if j==1:return dot(u,v)*dot(w,z)-dot(u,z)*dot(v,w)
    return dot(u,v)*dot(w,z)-dot(u,w)*dot(v,z)

def contract(tensors,limit=None,metric=True):
    # label contains line name and end. First transform the *tail* index to
    # its metric partner; matching then becomes a plain Kronecker sum.
    tensors=[(tuple(labs),data) for labs,data in tensors]
    if metric:
        tmp=[]
        for labels,data in tensors:
            loc=[i for i,l in enumerate(labels) if l.endswith('#t')]
            d={}
            for key,val in data.items():
                k=list(key); w=val
                for i in loc:w*=sign[k[i]];k[i]=partner[k[i]]
                d[tuple(k)]=w
            tmp.append((tuple(l.split('#')[0] for l in labels),d))
        tensors=tmp
    # contract shared labels first; minimize sparse product size
    while len(tensors)>1:
        pairs=[]
        for i,j in it.combinations(range(len(tensors)),2):
            la,a=tensors[i];lb,b=tensors[j];sh=set(la)&set(lb)
            if sh:pairs.append((len(a)*len(b)/(4**len(sh)),i,j))
        if not pairs: raise RuntimeError('disconnected contraction')
        _,i,j=min(pairs); la,a=tensors[i];lb,b=tensors[j]
        sh=[k for k in la if k in lb]; ai=[la.index(k) for k in sh];bi=[lb.index(k) for k in sh]
        ao=[k for k in range(len(la)) if k not in ai];bo=[k for k in range(len(lb)) if k not in bi]
        labels=tuple(la[k] for k in ao)+tuple(lb[k] for k in bo)
        index=defaultdict(list)
        for k,w in b.items():index[tuple(k[h] for h in bi)].append((tuple(k[h] for h in bo),w))
        d={}
        for k,v in a.items():
            key=tuple(k[h] for h in ao)
            for z,w in index.get(tuple(k[h] for h in ai),[]):
                q=key+z;prod=v*w
                if limit is not None:prod=trunc(prod,limit)
                if prod:d[q]=d.get(q,Z if limit is not None else 0)+prod
        d={k:w for k,w in d.items() if w}
        tensors=[v for h,v in enumerate(tensors) if h not in (i,j)]+[(labels,d)]
    labels,d=tensors[0]
    return labels,d

SUB1=('k','r','H1','T1');SUB2=('kb','rb','H2','T2')
SPL1=('leg1','a1');SPL2=('leg2','a2')
def sub(a):return 1 if a in SUB1 else 2 if a in SUB2 else 0

class Graph:
    def __init__(self,src,dst,eik1=None,eik2=None):
        self.name=(src,dst,eik1,eik2);ends={src,dst}
        s=int(sub(dst)==1)-int(sub(src)==1)
        self.s=s;self.src=src;self.dst=dst
        # momenta as linear combinations of K,L,p1,p2,p3
        K,L,P,Q,V=[tuple(int(i==j) for i in range(5)) for j in range(5)]
        def sm(*terms):return tuple(sum(c*v[i] for c,v in terms) for i in range(5))
        D={'kup':K,'rup':sm((1,V),(-1,K),(-s,L))}
        D['kbup']=sm((1,P),(-1,K),(int(dst in SPL1)-int(src in SPL1),L))
        D['rbup']=sm((1,Q),(-1,D['rup']),(int(dst in SPL2)-int(src in SPL2),L))
        enter=lambda a:1 if a==dst else -1
        for a,u,d in [('k','kup','kdn'),('r','rup','rdn'),('kb','kbup','kbdn'),('rb','rbup','rbdn')]:
            if a in ends:D[d]=sm((1,D[u]),(enter(a),L))
        for site,tip,a,b in [('T1','tip1','k','r'),('T2','tip2','kb','rb')]:
            if site in ends:D[tip]=sm((1,D.get(a+'dn',D[a+'up'])),(1,D.get(b+'dn',D[b+'up'])))
        if 'leg1' in ends:D['leg1in']=sm((1,P),(enter('leg1'),L))
        if 'leg2' in ends:D['leg2in']=sm((1,Q),(enter('leg2'),L))
        D['soft']=L
        se=lambda a:('soft','h' if a==dst else 't')
        vertices=[]
        def put(kind,slots,info=None):vertices.append((kind,slots,info))
        for leg,a,ext,up,upb,li in [('leg1','a1','P1','kup','kbup','leg1in'),('leg2','a2','P2','rup','rbup','leg2in')]:
            if leg in ends:
                put('g3',[(ext,'ext'),se(leg),(li,'t')]);put('g3',[(li,'h'),(up,'t'),(upb,'t')])
            elif a in ends:put('g4',[(ext,'ext'),se(a),(up,'t'),(upb,'t')])
            else:put('g3',[(ext,'ext'),(up,'t'),(upb,'t')])
        for S,(sk,sr,h,tipsite),(u,v,d,e,tip),eik in [(1,SUB1,('kup','rup','kdn','rdn','tip1'),eik1),(2,SUB2,('kbup','rbup','kbdn','rbdn','tip2'),eik2)]:
            here=sorted(ends.intersection((sk,sr,h,tipsite)))
            if eik:
                assert len(here)==1
                put('EIK',[(u,'h'),(v,'h'),se(here[0])],eik)
                for name in (d,e,tip):D.pop(name,None)
                continue
            a=d if sk in here else u; b=e if sr in here else v
            if sk in here:put('g3',[(u,'h'),se(sk),(d,'t')])
            if sr in here:put('g3',[(v,'h'),se(sr),(e,'t')])
            if tipsite in here:
                assert h not in here
                put('g3',[(a,'h'),(b,'h'),(tip,'t')]);put('eff2',[(tip,'h'),se(tipsite)])
            elif h in here:put('eff3',[(a,'h'),(b,'h'),se(h)])
            else:put('eff2',[(a,'h'),(b,'h')])
        self.lines=D;self.vertices=vertices
        # Independent check of momentum conservation with physical p3,p4.
        for kind,slots,_ in vertices:
            total=sm(*[(-1 if end=='t' else 1,P if lab=='P1' else Q if lab=='P2' else D[lab]) for lab,end in slots])
            if kind in ('eff2','eff3','EIK'):
                labs={lab for lab,_ in slots}
                h1=bool(labs&{'kup','kdn','rup','rdn','tip1'})
                total=sm((1,total),(-1,V)) if h1 else sm((1,total),(-1,P),(-1,Q),(1,V))
            assert not any(total),(self.name,kind,slots,total)

    def momenta(self,cp,cm,scaling):
        ep,em,et=scaling
        L=(t**ep*lp,t**em*lm,t**et*lx,t**et*ly)
        K=(x+cp*L[0]+t**2*A,t**2*B+cm*L[1],t*kx,t*ky)
        V=(x+t**2*dx,y+t**2*dy,t*qx,t*qy)
        base=[K,L,p,n,V]
        return {k:add(*[mul(c,v) for c,v in zip(co,base) if c]) for k,co in self.lines.items()}

    def colour(self,choices):
        tensors=[]
        for i,(kind,slots,info) in enumerate(self.vertices):
            labs=[l for l,_ in slots];labs=['external' if l in ('P1','P2') else l for l in labs]
            if kind in ('g3','eff3'):tensors.append((labs,F3))
            elif kind=='eff2':tensors.append((labs,{(a,a):1 for a in range(3)}))
            elif kind=='g4':
                pairs=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))][choices[i]]
                for a,b in pairs:tensors.append(([labs[a],labs[b],'internal_color'+str(i)],F3))
            elif kind=='EIK':
                vals={(a,b,c):F3.get((a,c,b) if info=='k' else (b,c,a),0) for a,b,c in it.product(range(3),repeat=3)}
                tensors.append((labs,{k:w for k,w in vals.items() if w}))
        labels,d=contract(tensors,metric=False)
        assert not labels,(self.name,labels)
        return d.get((),0)

    def evaluate(self,model,cp,cm,scaling,pol):
        mom=self.momenta(cp,cm,scaling)
        den=[dot(v,v) for v in mom.values()]
        for kind,slots,info in self.vertices:
            if kind=='EIK':
                a=mom[slots[0 if info=='k' else 1][0]];l=mom['soft'];l=l if slots[2][1]=='h' else mul(-1,l)
                den.append(2*dot(a,l))
        def val(p):return min(m[0] for m in p)
        assert all(den),self.name
        d0s=[val(w) for w in den]
        M=6+sum(scaling)+scaling[2]
        vd=sum(d0s);maxd=vd-M
        # no negative numerator orders: a region with maxd<0 is suppressed
        if maxd<0:return (C.zero,[]),vd,M
        assert maxd<=4,(self.name,maxd)
        dcoeff=[coeff(w,v) for w,v in zip(den,d0s)]
        tot=Z
        ext={'P1':p,'P2':n};extpol={'P1':BAS[pol[0]],'P2':BAS[pol[1]]}
        g4=[i for i,(kind,_,_) in enumerate(self.vertices) if kind=='g4']
        for cc in it.product(range(3),repeat=len(g4)):
            choices=dict(zip(g4,cc));col=self.colour(choices)
            if not col:continue
            tensors=[]
            for i,(kind,slots,info) in enumerate(self.vertices):
                ps=[ext[l] if end=='ext' else mom[l] if end=='h' else mul(-1,mom[l]) for l,end in slots]
                labs=[l+'#'+end for l,end in slots if end!='ext']
                internal=[j for j,(l,end) in enumerate(slots) if end!='ext']
                dat={}
                for key in it.product(range(4),repeat=len(internal)):
                    # tensor components contracted with basis vectors: lowering
                    # indices here; G inverse is G, so same metric on line.
                    us=[];k=iter(key)
                    for l,end in slots:us.append(extpol[l] if end=='ext' else BAS[next(k)])
                    if kind=='g3':z=v3(*ps,*us)
                    elif kind=='g4':z=v4(*us,choices[i])
                    elif kind=='eff2':z=v2(model,*ps,*us)
                    elif kind=='eff3':z=v3(*ps,*us) if model=='H' else -eps(add(*ps),*us)
                    elif kind=='EIK':z=-2*dot(ps[0 if info=='k' else 1],us[2])*v2(model,ps[0],ps[1],us[0],us[1])
                    else:raise ValueError(kind)
                    z=trunc(R(z),maxd)
                    if z:dat[key]=z
                tensors.append((labs,dat))
            labels,d=contract(tensors,limit=maxd)
            assert not labels,(self.name,labels)
            tot+=col*d.get((),Z)
        # At each graph, check that there is no term more singular than LP.
        # If one appears, don't silently discard it; the series needs extending.
        assert all(m[0]>=maxd for m in tot),(self.name,'superleading',maxd,tot)
        return (coeff(tot,maxd),dcoeff),vd,M

def combine(items):
    terms=[];common=Counter()
    for sg,(num,dens) in items:
        if not num:continue
        c=QQ(sg);fac=Counter()
        for d in dens:
            # normalize leading coefficient; factor monomials & products
            # (individual virtualities are at most quadratic).
            u,ff=d.factor_list();c/=u
            for pol,m in ff:fac[tuple(sorted(pol.items()))]+=m
        common|=fac;terms.append((num*c,fac))
    out=C.zero
    for num,fac in terms:
        for f,m in (common-fac).items():num*=C.from_dict(dict(f))**m
        out+=num
    return out

def test(args):
    start=time.time();cases=[];fail=[]; cache={}
    scalings={'soft':(1,1,1),'glauber':(2,2,1),'ultrasoft':(2,2,2),'hybrid12':(1,2,1),'hybrid21':(2,1,1)}
    pols=list(it.product((2,3),repeat=2)) if not args.quick else [(2,2)]
    def ev(g,m,cp,cm,scaling,pol):
        key=(g.name,m,cp,cm,scaling,pol)
        if key not in cache:
            cache[key]=g.evaluate(m,cp,cm,scaling,pol)[0]
            if args.debug:print('integrand',key,'terms',len(cache[key][0]),flush=True)
        return cache[key]
    for scale in args.scaling:
        sc=scalings[scale]
        for m in args.model:
            for S,sites,other in [(1,SUB1,SUB2),(2,SUB2,SUB1)]:
                for src in (*other,*SPL1,*SPL2):
                    if args.src and src not in args.src:continue
                    default=-1 if S==1 else 0 # corrected below for src at S1
                    default= -1 if S==1 else (1 if sub(src)==1 else 0)
                    # sigma1 = +1 if dst=S1, -1 if src=S1, else 0
                    rout=[(default,0)]
                    if src in SPL1:rout.append((default,-1))
                    elif src in SPL2:rout.append((default+1,0))
                    for cp,cm in rout:
                        for pol in pols:
                            vals=[ev(Graph(src,dst),m,cp,cm,sc,pol) for dst in sites]
                            if scale=='soft':
                                eik=[ev(Graph(src,dst,**({'eik1':w} if S==1 else {'eik2':w})),m,cp,cm,sc,pol) for dst,w in zip(sites[:2],('k','r'))]
                                rem=combine([(1,v) for v in vals]+[(-1,v) for v in eik])
                                bad=bool(rem)
                            else:
                                # For non-soft scalings test only effective-vertex attachments
                                # (either end). Do not infer a full eikonal reduction here.
                                bad=any(vals[i][0] for i,dst in enumerate(sites) if src.startswith(('H','T')) or dst.startswith(('H','T')))
                            tag=[scale,m,S,src,cp,cm,pol]
                            if bad:
                                fail.append(tag);print('FAIL',tag,flush=True)
                                if args.stop:raise AssertionError((tag,str(rem)[:400] if scale=='soft' else str(vals)[:400]))
                            cases.append(tag)
                        print('completed',scale,m,S,src,cp,cm,'cases',len(cases),'seconds',round(time.time()-start,2),flush=True)
    out={'cases':len(cases),'unique_integrands':len(cache),'failures':fail,'scope':'symbolic homogeneous integrand leading power only; no overlap or exceptional-boundary result'}
    print(json.dumps(out),flush=True)
    assert not fail,fail
    if args.output:open(args.output,'w').write(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--debug',action='store_true');cli.add_argument('--quick',action='store_true');cli.add_argument('--model',nargs='+',default=['H','A']);cli.add_argument('--scaling',nargs='+',default=['soft']);cli.add_argument('--src',nargs='+');cli.add_argument('--stop',action='store_true');cli.add_argument('--output');test(cli.parse_args())
