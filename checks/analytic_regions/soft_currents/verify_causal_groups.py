#!/usr/bin/env python3
"""Check LP rational cancellations without identifying opposite i0 signs.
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
    out=defaultdict(list);mixed=[]
    for sg,(num,dens) in terms:
        if not num:continue
        # Split known nonzero hard factors from singular polynomials; retain
        # the sign of every propagator multiplying its i0.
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
        for (key,s),count in list(signed.items()):
            if signed.get((key,-s)):mixed.append(key)
            p=C.from_dict(dict(key))
            for i in range(count):
                q,r=divmod(num,p)
                if r:break
                num=q;signed[(key,s)]-=1
        out[tuple(sorted((k,v) for k,v in signed.items() if v))].append((sg,(num,smooth)))
    nonzero=[k for k,term in out.items() if ds.rational_sum(term)]
    signs=defaultdict(set)
    for grp in out:
        for (poly,s),power in grp:
            if power:signs[poly].add(s)
    conflicts=sum(len(z)>1 for z in signs.values())
    return len(out),len(nonzero),len(mixed),conflicts

def main(args):
    cases=passed=mixed=conflicts=0;start=time.time();failure=[]
    for m in args.model:
        for S,sites,other in [(1,SUB1,SUB2),(2,SUB2,SUB1)]:
            for src in (*other,*SPL1,*SPL2):
                cp=-1 if S==1 else (1 if sub(src)==1 else 0);rout=[(cp,0)]
                if src in SPL1:rout.append((cp,-1))
                elif src in SPL2:rout.append((cp+1,0))
                for cp,cm in rout:
                    for pol in ([(2,2)] if args.quick else it.product((2,3),repeat=2)):
                        v=[ds.evaluate(Graph(src,a),m,cp,cm,(1,1,1),pol) for a in sites]
                        e=[ds.evaluate(Graph(src,a,**({'eik1':w} if S==1 else {'eik2':w})),m,cp,cm,(1,1,1),pol) for a,w in zip(sites[:2],('k','r'))]
                        n,f,mix,conf=groups([(1,z) for z in v]+[(-1,z) for z in e]);cases+=1;mixed+=bool(mix);conflicts+=bool(conf)
                        if not f and not mix:passed+=1
                        else:failure.append([m,S,src,cp,cm,pol,n,f,mix,conf])
                    print('completed',m,S,src,cp,cm,'pass',passed,'/',cases,'seconds',round(time.time()-start,1),flush=True)
    result={'cases':cases,'strict_group_passes':passed,'cases_with_coincident_opposite_sign_denominators':mixed,'cases_with_cross_term_sign_conflicts':conflicts,'diagnostics':failure}
    print(json.dumps(result),flush=True)
    if args.output:open(args.output,'w').write(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--model',nargs='+',default=['H','A']);p.add_argument('--quick',action='store_true');p.add_argument('--output');main(p.parse_args())
