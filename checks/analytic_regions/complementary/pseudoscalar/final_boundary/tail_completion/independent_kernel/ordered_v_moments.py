#!/usr/bin/env python3
"""Exact ordered eta=0 v moments by causal Hermite divided differences.

The cubic weight is neutral: in the supplied source23 decomposition the
six-denominator contribution uses Q(v), not the raw transverse T(v).
No project imports and no serialized inputs are used.
"""
from pathlib import Path
from functools import lru_cache
import json
import mpmath as mp

mp.mp.dps=65
HERE=Path(__file__).resolve().parent
RESULTS={"scope":"eta=0 first at finite original widths and lambda; six-denominator polynomial-weight contribution only", "checks":[]}


def check(name,lhs,rhs,tol=mp.mpf("1e-32")):
    error=abs(lhs-rhs)
    assert error<tol*(1+abs(rhs)),(name,lhs,rhs,error)
    RESULTS["checks"].append({"name":name,"passed":True,"absolute_error":mp.nstr(error,14)})
    print("PASS",name,mp.nstr(error,9),flush=True)


def log_integral(r,b):
    """Integral of 1/(v-r) from -b to 0 on the original real path."""
    return mp.log(-r)-mp.log(-b-r)


def hermite_divided_difference(fn,nodes):
    nodes=tuple(sorted(nodes,key=lambda z:(mp.re(z),mp.im(z))))
    @lru_cache(None)
    def rec(zs):
        if len(zs)==1:
            return fn(zs[0])
        if all(z==zs[0] for z in zs):
            return mp.diff(fn,zs[0],len(zs)-1)/mp.factorial(len(zs)-1)
        return (rec(zs[1:])-rec(zs[:-1]))/(zs[-1]-zs[0])
    return rec(nodes)


def quadratic_roots(a2,a1,a0):
    disc=mp.sqrt(a1*a1-4*a2*a0)
    return [(-a1+disc)/(2*a2),(-a1-disc)/(2*a2)]


def moment_from_roots(nodes,b,n,power,leading):
    assert n in range(4) and power in (1,2) and len(nodes)==power+2
    fn=lambda r:r**n*(r+b)**power*log_integral(r,b)
    value=hermite_divided_difference(fn,nodes)
    if n==2:
        value+=b
    if n==3:
        value+=b*mp.fsum(nodes)+(power-mp.mpf(1)/2)*b*b
    return value/leading


def real_integral(fn,left,right,nodes):
    pts={mp.mpf(left),mp.mpf(right),(left+right)/2}
    for r in nodes:
        center=mp.re(r)
        width=abs(mp.im(r))
        for shift in (-2,-mp.mpf(1)/2,0,mp.mpf(1)/2,2):
            point=center+shift*width
            if left<point<right:
                pts.add(point)
    return mp.quad(fn,sorted(pts))


def physical_case(index,h,y,B,E,H,C,lam):
    b=1-y
    bh=1-h
    kappa=-lam*lam*C/(2*bh)
    p2=-H
    p1=y*(B-E)-b*H
    p0=y*b*B
    proots=quadratic_roots(p2,p1,p0)
    kroots=quadratic_roots(-2*bh,-2*bh*b+lam*lam*(E-C),-lam*lam*b*C)
    P=lambda v:p2*v*v+p1*v+p0
    K=lambda v:-2*bh*v*(v+b)-lam*lam*C*(v+b)+lam*lam*v*E
    check(f"P root factorization case {index}",P(mp.mpf(2)/7),p2*mp.fprod(mp.mpf(2)/7-r for r in proots))
    check(f"restored K root factorization case {index}",K(-b/3),(-2*bh)*mp.fprod(-b/3-r for r in kroots))
    for n in range(4):
        nodes=proots+[kappa]
        closed=moment_from_roots(nodes,b,n,1,-H)
        numeric=real_integral(lambda v:(v+b)*v**n/(P(v)*(v-kappa)),-b,0,nodes)
        check(f"ordered Cauchy moment n={n}, case {index}",numeric,closed)
        nodes=proots+kroots
        closed_restored=moment_from_roots(nodes,b,n,2,2*bh*H)
        numeric_restored=real_integral(lambda v:(v+b)**2*v**n/(P(v)*K(v)),-b,0,nodes)
        check(f"ordered restored-chi-slope moment n={n}, case {index}",numeric_restored,closed_restored)
    # The prescribed common widths imply this exact sign on the original
    # negative support interval; it prevents a real pole in these quadratures.
    delta=-mp.im(B)
    for v in (-b*mp.mpf(1)/4,-b*mp.mpf(3)/4):
        check(f"original P imaginary part v={v}, case {index}",mp.im(P(v)),delta*(v*v+b*v-y*b))
        check(f"original K imaginary part v={v}, case {index}",mp.im(K(v)),lam*lam*delta*b)


def confluent_checks():
    b=mp.mpf(2)/5
    r=-mp.mpf(1)/5+mp.j*mp.mpf(3)/10
    s=mp.mpf(2)/7-mp.j*mp.mpf(2)/5
    for power,nodes in ((1,[r,r,s]),(2,[r,r,r,s])):
        for n in (0,3):
            leading=mp.mpc(1)
            closed=moment_from_roots(nodes,b,n,power,leading)
            numeric=real_integral(lambda v:v**n*(v+b)**power/mp.fprod(v-z for z in nodes),-b,0,nodes)
            check(f"confluent Hermite moment power={power}, n={n}",numeric,closed)


def main():
    physical_case(0,mp.mpf(2)/5,mp.mpf(3)/5,
                  mp.mpf(9)/10-mp.j*mp.mpf(7)/10,
                  mp.mpf(13)/10-mp.j*mp.mpf(7)/10,
                  mp.mpf(7)/10-mp.j*mp.mpf(7)/10,
                  mp.mpf(7)/5-mp.j*mp.mpf(7)/10,
                  mp.mpf(1)/5)
    physical_case(1,mp.mpf(2)/3,mp.mpf(2)/5,
                  mp.mpf(17)/10-mp.j*mp.mpf(2)/5,
                  mp.mpf(3)/5-mp.j*mp.mpf(2)/5,
                  mp.mpf(6)/5-mp.j*mp.mpf(2)/5,
                  mp.mpf(4)/5-mp.j*mp.mpf(2)/5,
                  mp.mpf(3)/20)
    confluent_checks()
    RESULTS["normalization"]={
        "Cauchy_six_master":"-i/(16*pi*A*E) times sum W_n M_n",
        "original_k_without_chi_slope":"multiply Cauchy result by -1/[2(1-h)]",
        "restored_k_chi_slope":"-i/(16*pi*A*E) times sum W_n Mtilde_n",
        "actual_weight":"W=Q=T_raw-n0*H-y*g*v*(v+1)*E for the supplied source23 six-denominator term",
        "other_contact":"The independently retained H31*M0 contribution is not included in these six-denominator moments."
    }
    RESULTS["limits"]="Eta is taken to zero first at finite lambda and original widths. No eta/v/lambda interchange or full original-graph boundary is claimed."
    (HERE/"ordered_v_moments_results.json").write_text(json.dumps(RESULTS,indent=2)+"\n")
    print(f"All {len(RESULTS['checks'])} ordered moment checks passed.",flush=True)


if __name__=="__main__":
    main()
