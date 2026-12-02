#!/usr/bin/env python3
"""Check LP rational cancellations after combining identical signed groups.
The certificate groups signed denominators after cancelling exact numerator
factors. It does not define products at intersecting pinch surfaces: those
require overlap subtractions. A nonzero group is a diagnostic, not a proof of
an uncancelled delta term.
"""
from collections import Counter,defaultdict
import itertools as it,json,argparse,time
import verify_dimensional_soft as ds
from verify_full_soft import Graph,SUB1,SUB2,SPL1,SPL2,sub
from sympy import QQ
C=ds.C
x,y=C.gens[:2]
positive={x:1,y:1,x-1:-1,y-1:-1} if False else {tuple(sorted(z.items())):sg for z,sg in [(x,1),(y,1),(x-1,-1),(y-1,-1)]}

def groups(terms):
    # Combine complete numerators at identical signed denominators first.
    out=defaultdict(list);mixed=[]
    for sg,(num,dens) in terms:
        if not num:continue
        signed=Counter();smooth=[]
        for d in dens:
            c,fac=d.factor_list();s=1 if c>0 else -1
            hard=C(c);sing=[]
            for pol,k in fac:
                key=tuple(sorted(pol.items()))
                if key in positive:
                    hard*=pol**k;s*=positive[key]**k
                else:sing.append((pol,k))
            smooth.append(hard)
            if not sing:continue
            assert len(sing)==1 and sing[0][1]==1,(d,fac)
            pol=sing[0][0];signed[(tuple(sorted(pol.items())),s)]+=1
        for (key,s),count in signed.items():
            if signed.get((key,-s)):mixed.append(key)
        out[tuple(sorted(signed.items()))].append((sg,(num,smooth)))
    red=defaultdict(list)
    for g,ts in out.items():
        common=Counter();rows=[]
        for sg,(num,dens) in ts:
            f=Counter();c=QQ(sg)
            for d in dens:
                a,ff=d.factor_list();c/=a
                for p,k in ff:f[tuple(sorted(p.items()))]+=k
            common|=f;rows.append((c*num,f))
        num=C.zero
        for n,f in rows:
            for p,k in (common-f).items():n*=C.from_dict(dict(p))**k
            num+=n
        if not num:continue
        signed=Counter(dict(g))
        for (key,s),count in list(signed.items()):
            pol=C.from_dict(dict(key))
            for i in range(count):
                q,r=divmod(num,pol)
                if r:break
                num=q;signed[(key,s)]-=1
        smooth=[C.from_dict(dict(p)) for p,k in common.items() for _ in range(k)]
        red[tuple(sorted((k,v) for k,v in signed.items() if v))].append((1,(num,smooth)))
    nonzero=[k for k,term in red.items() if ds.rational_sum(term)]
    signs=defaultdict(set)
    for grp in red:
        for (poly,s),power in grp:
            if power:signs[poly].add(s)
    conflicts=sum(len(z)>1 for z in signs.values())
    return len(red),len(nonzero),len(mixed),conflicts

def check_chart(g, term, cp, cm):
    num, dens=term
    if not num:return 0
    # The only nonzero LP terms at ordinary soft scaling have both ends
    # on the two fusion subsystems. All parent/splitting sources vanish.
    assert sub(g.src) and sub(g.dst) and sub(g.src)!=sub(g.dst),g.name
    assert cm==0 and cp==-g.s,g.name
    R=ds.R; x,y,A,B=R.gens[1:5]; dx=R.gens[13];t=R.gens[0]
    mom=ds.momenta(g,cp,cm,(1,1,1))
    def leading(v):return ds.coeff(v,ds.val(v))
    def tr2(v):return ds.dot((ds.Z,ds.Z,*v[2:]),(ds.Z,ds.Z,*v[2:]))
    K2=ds.coeff(tr2(mom['kup']),2);W2=ds.coeff(tr2(mom['rup']),2)
    X=ds.coeff(2*x*B,0);Y=ds.coeff(2*y*(dx-A),0)
    expected=[K2+X,K2-ds.coeff(2*(1-x)*B,0),W2+Y,W2-ds.coeff(2*(1-y)*(dx-A),0)]
    rem=list(dens)
    for d in expected:rem.remove(d)
    rem.remove(leading(ds.dot(mom['soft'],mom['soft'])))
    # Remaining factors are hard polynomials in fractions or pure linear
    # soft longitudinal denominators. At nonzero ell_T the gluon pole does
    # not intersect lp=0 or lm=0; A/B poles within each beam are separated.
    lp,lm=C.gens[8:10]
    for d in rem:
        u,ff=d.factor_list()
        for f,k in ff:assert tuple(sorted(f.items())) in positive or f in (lp,lm),(g.name,d)
    return 1

def main(args):
    cases=passed=mixed=conflicts=nonzero_charts=0;start=time.time();failure=[]
    for m in args.model:
        for S,sites,other in [(1,SUB1,SUB2),(2,SUB2,SUB1)]:
            for src in (*other,*SPL1,*SPL2):
                cp=-1 if S==1 else (1 if sub(src)==1 else 0);rout=[(cp,0)]
                if src in SPL1:rout.append((cp,-1))
                elif src in SPL2:rout.append((cp+1,0))
                for cp,cm in rout:
                    for pol in ([(2,2)] if args.quick else it.product((2,3),repeat=2)):
                        vg=[Graph(src,a) for a in sites]
                        eg=[Graph(src,a,**({'eik1':w} if S==1 else {'eik2':w})) for a,w in zip(sites[:2],('k','r'))]
                        v=[ds.evaluate(g,m,cp,cm,(1,1,1),pol) for g in vg]
                        e=[ds.evaluate(g,m,cp,cm,(1,1,1),pol) for g in eg]
                        nonzero_charts+=sum(check_chart(g,z,cp,cm) for g,z in zip(vg+eg,v+e))
                        n,f,mix,conf=groups([(1,z) for z in v]+[(-1,z) for z in e]);cases+=1;mixed+=bool(mix);conflicts+=bool(conf)
                        if not f and not mix:passed+=1
                        else:failure.append([m,S,src,cp,cm,pol,n,f,mix,conf])
                    print('completed',m,S,src,cp,cm,'pass',passed,'/',cases,'seconds',round(time.time()-start,1),flush=True)
    result={'cases':cases,'strict_group_passes':passed,'cases_with_coincident_opposite_sign_denominators':mixed,'cases_with_cross_term_sign_conflicts':conflicts,'diagnostics':failure,'nonzero_chart_checks':nonzero_charts}
    print(json.dumps(result),flush=True)
    if args.output:open(args.output,'w').write(json.dumps(result,indent=2)+'\n')
    assert passed==cases and mixed==0 and conflicts==0,result
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--model',nargs='+',default=['H','A']);p.add_argument('--quick',action='store_true');p.add_argument('--output');main(p.parse_args())
