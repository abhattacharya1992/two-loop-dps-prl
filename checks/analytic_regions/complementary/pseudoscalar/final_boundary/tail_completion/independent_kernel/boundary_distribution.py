#!/usr/bin/env python3
"""The v=0 distribution of the supplied outer longitudinal master only.

Self-contained: no imports from project source or serialized results.  The
simultaneous limit is not promoted to the original covariant graph, whose
discarded daughter slopes need to be restored in that limit.
"""
from pathlib import Path
import json
import mpmath as mp

mp.mp.dps = 55
HERE = Path(__file__).resolve().parent
RESULTS = {"scope": "mathematical v=0 boundary of the derived outer master, not of the original covariant graph", "checks": []}


def check(name, lhs, rhs, tol=mp.mpf("1e-25")):
    error=abs(lhs-rhs)
    assert error < tol*(1+abs(rhs)), (name,lhs,rhs,error)
    RESULTS["checks"].append({"name":name,"passed":True,"absolute_error":mp.nstr(error,14)})
    print("PASS",name,mp.nstr(error,9),flush=True)


def j(c,eta):
    if eta == 0:
        return mp.j*mp.pi*(1 if mp.im(c)>=0 else -1)
    return mp.pi*((-c)**(-eta)-c**(-eta))/mp.sin(mp.pi*eta)


def j_upper_positive(h,eta):
    return mp.j*mp.pi*mp.exp(mp.j*mp.pi*eta/2)*h**(-eta)/mp.cos(mp.pi*eta/2)


def cusp_phi(L,z,eta):
    if eta == 0:
        return mp.log(L-z)-mp.log(-z)
    return -L**(eta+1)*mp.hyp2f1(1,eta+1,eta+2,L/z)/((eta+1)*z)


def cusp_pair(left,right,kappa,eta):
    return cusp_phi(right,kappa,eta)+cusp_phi(left,-kappa,eta)


def cusp_pair_series(left,right,kappa,eta,n=100):
    leading=(left**eta+right**eta)/eta-mp.pi*(kappa**eta+(-kappa)**eta)/mp.sin(mp.pi*eta)
    rest=mp.fsum((kappa**m*right**(eta-m)+(-kappa)**m*left**(eta-m))/(m-eta) for m in range(1,n+1))
    return leading-rest


def b_eta(z,eta):
    if eta == 0:
        return mp.mpc(0)
    return (-mp.digamma(1+eta)-mp.euler+1/eta-mp.pi*z**eta/mp.sin(mp.pi*eta)
            -z/(1-eta)*mp.hyp2f1(1,1-eta,2-eta,z)
            +mp.log(z)-mp.log(1-z)+mp.pi*mp.tan(mp.pi*eta/2))


def b_eta_derivative(z,eta):
    if eta == 0:
        return mp.mpc(0)
    return (1/z-mp.pi*eta*z**(eta-1)/mp.sin(mp.pi*eta)
            -eta/(1-eta)*mp.hyp2f1(1,1-eta,2-eta,z))


def b_eta_linear(z):
    return mp.pi**2/6-mp.polylog(2,z)-mp.log(z)**2/2


def joint_subtracted_real_integral(h,B,C,eta):
    k=-C/(2*(1-h))
    base=h**(-eta)
    jp=mp.j*mp.pi*mp.exp(mp.j*mp.pi*eta/2)/mp.cos(mp.pi*eta/2)
    jm=-mp.j*mp.pi*mp.exp(-mp.j*mp.pi*eta/2)/mp.cos(mp.pi*eta/2)
    def integrand(t):
        if t == 0:
            return base*(jp+jm)/k
        fp=(h-B/(2*t))**(-eta)
        fm=(h+B/(2*t))**(-eta)
        return jp*(fp-base)/(t-k)+jm*(fm-base)/(-t-k)
    return mp.quad(integrand,[0,mp.mpf("0.1"),1,4,mp.inf])/(2*mp.pi)


def exact_m6(v,eta,h,y,A,B,E,H,lam,nu):
    if v < y-1 or v > y:
        return mp.mpc(0)
    a=h/lam**2
    ch=-A/(2*h)-H/(2*y)
    pref=nu**eta*lam**(-2*eta)
    if v < 0:
        dn=E/(2*(v+1-y))-B/(2*v)
        cs=dn+A/(2*(1-h))
        fl=-2*y*dn-H
        return pref*(j(a+cs,eta)-j(a+ch,eta))/(16*mp.pi*A*E*v*fl)
    cl=E/(2*(v-y))-A/(2*h)-B/(2*v)
    return -pref*(j(a+ch,eta)-j(a+cl,eta))/(32*mp.pi*A*E*y*v*(ch-cl))


def checks_cusp():
    left=mp.mpf(2)/5
    right=mp.mpf(3)/5
    eta=mp.mpf(2)/5
    kappa=-mp.mpf(3)/50+mp.j/50
    numeric=mp.quad(lambda t:t**eta/(t-kappa),[0,right])+mp.quad(lambda t:t**eta/(t+kappa),[0,left])
    closed=cusp_pair(left,right,kappa,eta)
    check("fixed-lambda causal cusp hypergeometric integral",numeric,closed)
    check("cusp nonanalytic kappa^eta term and exact convergent power series",closed,cusp_pair_series(left,right,kappa,eta))
    const_numeric=mp.quad(lambda v:1/(v-kappa),[-left,0,right])
    const_closed=mp.log(right-kappa)-mp.log(-left-kappa)
    check("causal constant convolution, no extra PV",const_numeric,const_closed)
    h=mp.mpf(2)/5
    lam=mp.mpf(1)/20
    B=mp.mpf(9)/10-mp.j/3
    C=mp.mpf(7)/5-mp.j/3
    kappa=-lam**2*C/(2*(1-h))
    d=mp.j*mp.pi*mp.exp(-mp.j*mp.pi*eta/2)*(2/B)**eta/mp.cos(mp.pi*eta/2)
    lhs=d*(kappa**eta+(-kappa)**eta)
    rhs=2*mp.j*mp.pi*lam**(2*eta)*(C/((1-h)*B))**eta
    check("inherited kappa branches and explicit lambda^(2 eta) overlap",lhs,rhs)
    check("cusp eta0 formula",cusp_pair(left,right,kappa,0),mp.log(right-kappa)+mp.log(left+kappa)-mp.log(-kappa)-mp.log(kappa))


def checks_joint():
    h=mp.mpf(2)/5
    cases=[(mp.mpf(9)/10-mp.j*mp.mpf(4)/5,mp.mpf(7)/5-mp.j*mp.mpf(4)/5,mp.mpf(2)/5),
           (mp.mpf(7)/5-mp.j*mp.mpf(4)/5,mp.mpf(9)/10-mp.j*mp.mpf(4)/5,mp.mpf(1)/4),
           (mp.mpf(1)/5-mp.j*mp.mpf(9)/10,mp.mpf(17)/10-mp.j*mp.mpf(9)/10,-mp.mpf(1)/5)]
    for index,(B,C,eta) in enumerate(cases):
        z=h*C/(h*C+(1-h)*B)
        assert 0<mp.re(z)<1
        numeric=joint_subtracted_real_integral(h,B,C,eta)
        closed=mp.j*h**(-eta)*b_eta(z,eta)
        check(f"joint-scaled causal real integral case {index}",numeric,closed)
        derivative=mp.diff(lambda zz:b_eta(zz,eta),z)
        check(f"exact z derivative case {index}",derivative,b_eta_derivative(z,eta))
        de=mp.mpf("1e-12")
        eta_deriv=(b_eta(z,de)-b_eta(z,-de))/(2*de)
        check(f"regular eta0 coefficient case {index}",eta_deriv,b_eta_linear(z),mp.mpf("1e-21"))
    for eta in (mp.mpf(1)/5,-mp.mpf(1)/4):
        # Exact z=1 limit after the zero-balanced Gauss terms are combined.
        limit=(-mp.digamma(1+eta)+mp.digamma(1-eta)+1/eta
               -mp.pi/mp.sin(mp.pi*eta)+mp.pi*mp.tan(mp.pi*eta/2))
        check(f"B_eta(1)=0 by digamma reflection eta={eta}",limit,0)


def checks_joint_map():
    h=mp.mpf(2)/5
    y=mp.mpf(3)/5
    eta=mp.mpf(2)/5
    nu=mp.mpf(6)/5
    A=mp.mpf(11)/10-mp.j*mp.mpf(4)/5
    B=mp.mpf(9)/10-mp.j*mp.mpf(4)/5
    E=mp.mpf(13)/10-mp.j*mp.mpf(4)/5
    H=mp.mpf(7)/10-mp.j*mp.mpf(4)/5
    lam=mp.mpf("1e-7")
    for w in (-mp.mpf(7)/10,mp.mpf(2)/5,mp.mpf(3)):
        actual=exact_m6(lam**2*w,eta,h,y,A,B,E,H,lam,nu)
        inner=nu**eta*(j(h-B/(2*w),eta)-j_upper_positive(h,eta))/(16*mp.pi*A*E*y*B)
        check(f"simultaneous scaled-kernel map w={w}",actual,inner,mp.mpf("1e-12"))


def main():
    checks_cusp()
    checks_joint()
    checks_joint_map()
    RESULTS["formulae"]={
        "kappa":"-lambda^2*C_delta/[2(1-h)] (upper)",
        "z":"h*C_delta/[h*C_delta+(1-h)*B]",
        "subtracted_joint_Cauchy_integral":"i*W(0)*(nu/h)^eta*B_eta(z)/(16*pi*A*E*y*B), with dv/(2pi)",
        "actual_k_denominator_factor":"multiply the Cauchy result by -1/[2(1-h)]",
        "B_eta_linear":"eta*(pi^2/6-Li2(z)-log(z)^2/2)+O(eta^2)",
        "eta0_endpoint_log":"i*W(0)/(16*pi*A*E*y*B)*(log(1-y+kappa)-log(kappa))",
        "actual_weight":"W is a neutral test weight; W=Q, not raw T, for the supplied source23 six-denominator term. Other contacts remain separate.",
        "uniformity":"Fixed positive original widths, fixed interior h,y. No global transverse or covariant-graph conclusion."
    }
    RESULTS["obstruction"]="In v=lambda^2*w, the already-contoured Z pole is O(lambda^-2), hence original z=lambda^2*Z is O(1). Daughter slopes approximated by h and 1-h in the outer chart can change by O(1); they must be restored to establish the original graph boundary."
    (HERE/"boundary_distribution_results.json").write_text(json.dumps(RESULTS,indent=2)+"\n")
    print(f"All {len(RESULTS['checks'])} boundary checks passed.",flush=True)


if __name__ == "__main__":
    main()
