#!/usr/bin/env python3
"""Independent causal U,Z,chi denominator master from the supplied equations.

No project imports or serialized inputs.  This module owns only its current
directory and writes its freshly evaluated checks beside this source.
"""
from pathlib import Path
import json
import mpmath as mp
import sympy as sp


mp.mp.dps = 55
HERE = Path(__file__).resolve().parent
RESULTS = {"scope": "fixed real v away from 0, y-1, y; common causal widths; no full channel conclusion", "checks": []}


def record(name, error=None, detail=None):
    row = {"name": name, "passed": True}
    if error is not None:
        row["absolute_error"] = mp.nstr(error, 12)
    if detail is not None:
        row["detail"] = detail
    RESULTS["checks"].append(row)
    print("PASS", name, "" if error is None else mp.nstr(error, 8), flush=True)


def check_close(name, lhs, rhs, tolerance=mp.mpf("1e-25")):
    error = abs(lhs-rhs)
    assert error < tolerance*(1+abs(rhs)), (name, lhs, rhs, error)
    record(name, error)


def symbolic_checks():
    h, y, v, w, A, B, E, H = sp.symbols("h y v w A B E H", nonzero=True)
    b = 1-h
    up = A/(2*h)
    us = -A/(2*b)
    dn = E/(2*(v+1-y))-B/(2*v)
    ch = -up-H/(2*y)
    cl = dn-up
    cs = dn-us
    fl = -2*y*dn-H
    dhl = fl
    # Closing chi below at its n pole gives +i/(2 E).  Closing U
    # below gives -i times the p and ell residues, hence +(res_p+res_l)/(2E).
    rp = -1/(16*A*E*y*v*(w-ch)*(w-cl))
    rl = 1/(16*v*E*h*b*dhl*(w-cl)*(w-cs))
    combined = (1/(w-cs)-1/(w-ch))/(8*A*E*v*fl)
    assert sp.factor(rp+rl-combined) == 0
    record("left six-denominator cancellation of same-side intermediate pole")
    r5p = 1/(8*A*E*v*(w-cl))
    r5l = 1/(16*v*E*h*b*(w-cl)*(w-cs))
    assert sp.factor(r5p+r5l-1/(8*A*E*v*(w-cs))) == 0
    record("left H-contact causal rational identity")
    g, Z, chi = sp.symbols("g Z chi")
    n0 = g*v*(v+1-y)*(v+2-y)
    alphaz = -2*y*n0
    alphachi = 2*y*g*v*(1-y)*(v+1-y)
    decomposed = -n0*(2*y*(Z-chi)-H)-y*g*v*(v+1)*(2*(v+1-y)*chi-E)-n0*H-y*g*v*(v+1)*E
    assert sp.factor(decomposed-alphaz*Z-alphachi*chi) == 0
    record("supplied numerator contact decomposition, with the original complex E and H")


def j_eta(c, eta):
    if eta == 0:
        return mp.j*mp.pi*(1 if mp.im(c)>0 else -1)
    return mp.pi*((-c)**(-eta)-c**(-eta))/mp.sin(mp.pi*eta)


def j_eta_prime(c, eta):
    if eta == 0:
        return mp.mpc(0)
    return mp.pi*eta*((-c)**(-eta-1)+c**(-eta-1))/mp.sin(mp.pi*eta)


def j_divided(c1, c2, eta):
    if abs(c1-c2) < mp.mpf("1e-40"):
        return j_eta_prime(c1, eta)
    return (j_eta(c1, eta)-j_eta(c2, eta))/(c1-c2)


def geometry(h,y,v,A,B,E,H):
    ch = -A/(2*h)-H/(2*y)
    dn = E/(2*(v+1-y))-B/(2*v)
    cs = dn+A/(2*(1-h))
    cl = E/(2*(v-y))-A/(2*h)-B/(2*v)
    fl = -2*y*dn-H
    return ch,cs,cl,fl


def r_fixed_w(kind,w,h,y,v,A,B,E,H):
    """Exact dU dchi/(2pi)^2 integral at Z=chi-U-w."""
    if v < y-1 or v > y:
        return mp.mpc(0)
    ch,cs,cl,fl = geometry(h,y,v,A,B,E,H)
    if kind == "six":
        if v < 0:
            return (1/(w-cs)-1/(w-ch))/(8*A*E*v*fl)
        return -1/(16*A*E*y*v*(w-ch)*(w-cl))
    if kind == "without_H":
        c = cs if v < 0 else cl
        return 1/(8*A*E*v*(w-c))
    if kind == "without_n":
        if v < 0:
            return mp.mpc(0)
        return -1/(16*A*(v-y)*y*v*(w-ch)*(w-cl))
    raise ValueError(kind)


def integrated(kind,eta,h,y,v,A,B,E,H,lam,nu):
    if v < y-1 or v > y:
        return mp.mpc(0)
    a = h/lam**2
    pref = nu**eta*lam**(-2*eta)
    ch,cs,cl,fl = geometry(h,y,v,A,B,E,H)
    if kind == "six":
        if v < 0:
            return pref*(j_eta(a+cs,eta)-j_eta(a+ch,eta))/(16*mp.pi*A*E*v*fl)
        return -pref*j_divided(a+ch,a+cl,eta)/(32*mp.pi*A*E*y*v)
    if kind == "without_H":
        c = cs if v < 0 else cl
        return pref*j_eta(a+c,eta)/(16*mp.pi*A*E*v)
    if kind == "without_n":
        if v < 0:
            return mp.mpc(0)
        return -pref*j_divided(a+ch,a+cl,eta)/(32*mp.pi*A*(v-y)*y*v)
    raise ValueError(kind)


def real_line(fn):
    return mp.quad(fn, [-mp.inf,-4,-1,0,1,4,mp.inf])


def numerical_checks():
    h=mp.mpf(2)/5
    y=mp.mpf(3)/5
    A=mp.mpf(11)/10-mp.j*mp.mpf(4)/5
    B=mp.mpf(9)/10-mp.j*mp.mpf(4)/5
    E=mp.mpf(13)/10-mp.j*mp.mpf(4)/5
    H=mp.mpf(7)/10-mp.j*mp.mpf(4)/5
    lam=mp.mpf(4)/5
    nu=mp.mpf(6)/5
    eta=mp.mpf(2)/5
    for v in (mp.mpf(-1)/5,mp.mpf(1)/3):
        star=E/(2*(v+1-y)) if v<0 else E/(2*(v-y))
        # Independent real U quadrature of the direct causal chi residue.
        for w in (mp.mpf(-2)/3,mp.mpf(3)/7):
            def remaining_u(u, with_h=True):
                den=(2*h*u-A)*(-2*(1-h)*u-A)*(2*v*(star-u-w)-B)
                if with_h:
                    den*=(-2*y*(u+w)-H)
                return mp.j/(2*E*den)
            numeric=real_line(lambda u:remaining_u(u)/(2*mp.pi))
            expected=r_fixed_w("six",w,h,y,v,A,B,E,H)
            check_close(f"real U contour check M6 v={v}, w={w}",numeric,expected)
            numeric5=real_line(lambda u:remaining_u(u,False)/(2*mp.pi))
            check_close(f"real U contour check no H v={v}, w={w}",numeric5,r_fixed_w("without_H",w,h,y,v,A,B,E,H))
        # Check the initial chi residue against a direct real chi integral.
        u=mp.mpf(1)/7
        w=mp.mpf(2)/9
        numeric_chi=real_line(lambda chi:1/((2*(v-y)*chi-E)*(2*(v+1-y)*chi-E)*(2*v*(chi-u-w)-B)*2*mp.pi))
        expected_chi=mp.j/(2*E*(2*v*(star-u-w)-B))
        check_close(f"real chi contour check v={v}",numeric_chi,expected_chi)
        a=h/lam**2
        for kind in ("six","without_H","without_n"):
            # Pair the two convergent halves only after choosing eta>0.  This
            # is a split of the original integral, not a new PV prescription.
            def t_integrand(t):
                if t == 0:
                    return mp.mpc(0)
                pair=r_fixed_w(kind,t-a,h,y,v,A,B,E,H)+r_fixed_w(kind,-t-a,h,y,v,A,B,E,H)
                return t**(-eta)*pair
            numeric=nu**eta*lam**(-2*eta)*mp.quad(t_integrand,[0,1,4,mp.inf])/(2*mp.pi)
            check_close(f"real regulator-variable quadrature {kind} v={v}",numeric,integrated(kind,eta,h,y,v,A,B,E,H,lam,nu))
        ch,cs,cl,fl=geometry(h,y,v,A,B,E,H)
        expected0=-mp.j/(8*A*E*v*fl) if v<0 else 0
        check_close(f"finite eta0 M6 v={v}",integrated("six",0,h,y,v,A,B,E,H,lam,nu),expected0)
        check_close(f"finite eta0 no H v={v}",integrated("without_H",0,h,y,v,A,B,E,H,lam,nu),mp.j/(16*A*E*abs(v)))
        check_close(f"finite eta0 no n v={v}",integrated("without_n",0,h,y,v,A,B,E,H,lam,nu),0)
    for v in (mp.mpf(-4)/5,mp.mpf(9)/10):
        u=mp.mpf(1)/7
        w=mp.mpf(2)/9
        actual=real_line(lambda chi:1/((2*(v-y)*chi-E)*(2*(v+1-y)*chi-E)*(2*v*(chi-u-w)-B)*2*mp.pi))
        check_close(f"vanishing causal chi support v={v}",actual,0)


def main():
    symbolic_checks()
    numerical_checks()
    RESULTS["prescription"] = {
        "pole_half_planes": "c_H upper; c_S lower for y-1<v<0; c_L upper for 0<v<y",
        "M6_eta_domain": "-1 < Re eta < 1 at fixed nonzero interior v",
        "M_without_n_eta_domain": "-1 < Re eta < 1 at fixed 0<v<y",
        "M_without_H_initial_domain": "0 < Re eta < 1; unique meromorphic continuation regular at eta=0",
        "eta0_M6_left": "-i/(8*A*E*v*F_L)",
        "eta0_M6_right": "0",
        "eta0_M_without_H": "i/(16*A*E*abs(v))",
        "eta0_M_without_n": "0",
        "endpoint_caution": "No interchange with v integration, transverse integrations, or slope-zero faces has been established here.",
    }
    (HERE/"kernel_results.json").write_text(json.dumps(RESULTS,indent=2)+"\n")
    print(f"All {len(RESULTS['checks'])} checks passed; no fixed-v eta pole.",flush=True)


if __name__ == "__main__":
    main()
