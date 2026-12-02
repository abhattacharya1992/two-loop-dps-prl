#!/usr/bin/env python3
"""Independent checks for the continuation audit; never rewrites conventions.

Inputs: current continuation's actual quark open tensor only. No earlier
coefficient, scalar endpoint, fitted target, or external project data is used.
"""
from pathlib import Path
import json
import sympy as s
import mpmath as m

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
m.mp.dps = 70
out = {"input": "quark/lp_tensor_results.json", "checks": {}}


def symbolic(name, value, expected=0):
    residual = s.factor(value - expected)
    assert residual == 0, (name, residual)
    out["checks"][name] = {"status": "PASS", "residual": str(residual)}
    print(name, "PASS", flush=True)


def numeric(name, value, expected, tol):
    error = abs(value - expected) / max(1, abs(value), abs(expected))
    assert error < m.mpf(tol), (name, value, expected, error)
    out["checks"][name] = {
        "status": "PASS", "value": m.nstr(value, 48),
        "expected": m.nstr(expected, 48),
        "relative_error": m.nstr(error, 12), "tolerance": tol,
    }
    print(name, "PASS", m.nstr(error, 7), flush=True)


# Exact residual-W partial fractions. C = K^2-i delta, with r=-C above
# and q=C below the real W axis, for x=1/2.
W, C = s.symbols("W C")
pf = -(1 / (4*C**2) * (1/(W+C) - 1/(W-C))
       + 1/(2*C) / (W-C)**2)
symbolic("causal_W_partial_fractions", pf, 1/((-W-C)*(W-C)**2))

# No gamma trace engine is imported: reading the independently generated
# open polynomial avoids running or modifying any existing result script.
raw = json.loads((ROOT / "quark/lp_tensor_results.json").read_text())
td = s.sympify(raw["euclidean_covariance_contraction"])
tq = s.sympify(raw["Tqq"])
D, eps, eta, q2 = s.symbols("D epsilon eta q2")
physical = {
    "x": s.Rational(1, 2), "y": s.Rational(1, 2),
    "AB": -1, "ef": -1, "Ae": -1, "Af": -1,
    "Be": -1, "Bf": -1,
    "Aq": 0, "Bq": 0, "eq": 0, "fq": 0, "qq": -q2,
}
sub = {s.Symbol(k): v for k, v in physical.items()}
td_component = s.factor(td.subs(sub))
tq_component = s.factor(tq.subs(sub))
symbolic("actual_component_T_delta", td_component, 4*(1-D))
symbolic("actual_component_T_qq", tq_component, -4*q2)
ir_component = s.factor((-td_component + 2*tq_component/q2)/(D*q2))
uv_component = s.factor(-td_component/D)
symbolic("actual_component_IR_angular_average", ir_component, 4*(D-3)/(D*q2))
symbolic("actual_component_UV_angular_average", uv_component, 4*(D-1)/D)
out["physical_component"] = {
    "choice": "x=y=1/2; A=B=e=f along transverse axis 1; q along axis 2",
    "T_delta": str(td_component), "T_qq": str(tq_component),
    "average_T_over_E_at_K_zero": str(ir_component) + " * K^2 + O(K^4)",
    "average_T_over_E_at_K_infinity": str(uv_component),
    "nonzero_near_D_2": True,
}


def J(exponent, c):
    """Analytic Cauchy integral of |w|^{-exponent}/(w-c)."""
    return m.pi*((-c)**(-exponent)-c**(-exponent))/m.sin(m.pi*exponent)


def Jprime(exponent, c):
    return (m.pi*exponent/m.sin(m.pi*exponent)
            *((-c)**(-exponent-1)+c**(-exponent-1)))


def W_closed(power, cc, lam, x=m.mpf(".5")):
    assert x == m.mpf(".5")
    cusp = x/lam**2
    r = -cc-cusp
    q = cc-cusp
    return -lam**(2*power)/(2*m.pi) * (
        (J(-power, r)-J(-power, q))/(4*cc**2)
        + Jprime(-power, q)/(2*cc))


pv = m.mpf("1.43")
cv = m.mpc(".71", "-.13")
lv = m.mpf(".53")
xv = m.mpf(".5")
cusp = xv/lv**2
integrand = lambda w: abs(xv-lv**2*w)**pv/((-w-cv)*(w-cv)**2)/(2*m.pi)
quadrature = m.quad(integrand, [-m.inf, -20, -3, -cv.real, 0,
                               cv.real, cusp, 5, 30, m.inf])
numeric("shifted_residual_W_real_axis", W_closed(pv, cv, lv), quadrature, "1e-25")

# At large K the moving cusp is negligible relative to W~K^2. The causal
# coefficient has a nonzero imaginary part; thus this is not merely an
# absolute-value bound whose leading signed contribution might cancel.
power, x = s.symbols("p x", positive=True)
im_general = ((power-1+x)*(2*x)**(-power)
              -(1-x)*(2*(1-x))**(-power))/4
symbolic("UV_W_imaginary_coefficient_at_half", im_general.subs(x, s.Rational(1, 2)),
         (power-1)/4)
cpp = (pv-1)/4*(-m.tan(m.pi*pv/2)+1j)
large_c = m.mpc("1e10", "-.13")
numeric("correlated_UV_nonzero_W_coefficient",
        W_closed(pv, large_c, lv)/(lv**(2*pv)*large_c**(pv-2)), cpp, "1e-8")
small_c = m.mpc("1e-10", "-2e-11")
numeric("K_zero_nonzero_W_double_pole",
        W_closed(pv, small_c, lv)*small_c**2,
        -1j*xv**pv/4, "1e-9")

ir_degree = s.expand((D-1)-2).subs(D, 2-2*eps)
uv_degree = s.expand((D-1)+(2*power-4)).subs({D: 2-2*eps, power: 2-2*eps-eta})
symbolic("residual_IR_radial_degree", ir_degree, -1-2*eps)
symbolic("residual_correlated_UV_radial_degree", uv_degree, 1-6*eps-2*eta)
out["shifted_residual_conditions"] = {
    "power": "p=d-2-eta=D-eta=2-2epsilon-eta",
    "W_fixed_K_absolute_tail": "|W|^(p-3); Re(2epsilon+eta)>0",
    "W_integrated_K_IR": "K^(-1-2epsilon); Re epsilon<0",
    "W_integrated_correlated_UV": "K^(1-6epsilon-2eta); Re(3epsilon+eta)>1",
    "common_epsilon_strip_near_eta_zero": False,
    "causal_UV_coefficient_x_half": "(p-1)/4*(-tan(pi*p/2)+i)",
    "K_zero_W_coefficient_x_half": "-i*x^p/(4*(K^2-i delta)^2)",
    "inference": "The isolated tadpole O(eta) cannot be moved through these residual integrals by dominated convergence. A further forest or a justified joint meromorphic continuation is required; no nonzero endpoint is inferred.",
}


# The earlier PS unpartitioned UV bound misses an unweighted K^-2 term.
# The same term cancels against the explicitly given L-soft extension.
def ps_kernels(t, ee):
    h = y = m.mpf(".5")
    delta = m.mpf(".07")
    zeta = m.mpf(".11")
    nu = m.mpf("1.17")
    K = (m.mpf(0), t)
    L = (m.mpf(".3"), m.mpf(".4"))
    qv = (m.mpf(0), m.mpf(1))
    add = lambda a, b, z=1: (a[0]+z*b[0], a[1]+z*b[1])
    norm = lambda a: a[0]**2+a[1]**2
    F = lambda a, b: -m.mpf(".5")*(a[0]*b[0]+a[1]*b[1])+m.mpf(".125")*a[0]*b[0]
    kmq = add(K, qv, -1)
    av = norm(add(K, L, -1))-1j*delta
    bv = norm(L)-1j*delta
    cvv = norm(K)-1j*delta
    ev = norm(add(qv, K, -1))-1j*delta
    hv = norm(add(L, add(qv, K, -1)))-1j*delta
    tt = av/h+cvv/(1-h)
    dd = bv-tt
    fg = hv+y*ev/(1-y)
    fw = -2j*y*zeta
    om0g, om1g = fg+y*tt, fg+y*bv
    om0w, om1w = fw+y*tt, fw+y*bv
    d0 = (1j*om0g)**(-ee)-(1j*om0w)**(-ee)
    d1 = (1j*om1g)**(-ee)-(1j*om1w)**(-ee)
    n12 = 16*h*y*F(K, kmq)
    n23 = -8*y*(1-h)*F(add(K, L, -1), kmq)
    n31 = 8*y*F(add(K, L, -(1-h)), kmq)
    pref = nu**ee*(2*y)**(ee-1)/(16*h*(1-h)*ev*bv*m.cos(m.pi*ee/2))
    full = -pref*(((1-h)*n12/cvv+h*n23/av)*d0+n31/dd*(d0-d1))
    soft = -nu**ee*(2*y)**ee/(4*m.cos(m.pi*ee/2))*F(K, kmq)/(ev*cvv)*(
        (1j*ev/(1-y))**(-ee)/bv-(1j*y)**(-ee)/(bv*(bv-2j*zeta)**ee))
    limit = -nu**ee*(1j*om1w)**(-ee)/(8*bv*m.cos(m.pi*ee/2))
    return full, soft, limit

ps_eta = m.mpf(".2")
seq = []
for t in (m.mpf("1e4"), m.mpf("1e8"), m.mpf("1e12")):
    full, soft, limit = ps_kernels(t, ps_eta)
    seq.append({"K": str(t), "K2_full": m.nstr(t*t*full, 40),
                "K2_subtracted": m.nstr(t*t*(full-soft), 40),
                "nonzero_limit": m.nstr(limit, 40)})
numeric("PS_unpartitioned_has_unweighted_K_minus_2_tail", t*t*full, limit, "1e-4")
numeric("PS_soft_extension_cancels_that_tail", t*t*(full-soft), m.mpc(0), "1e-9")
out["PS_unpartitioned_UV_counterexample"] = seq

# Exact massless divided-difference geometry, including the missing
# hierarchy around J=K-(1-h)L.
k2, l2, kl, hh = s.symbols("k2 l2 kl h")
T0 = (k2-2*kl+l2)/hh+k2/(1-hh)
j2 = k2-2*(1-hh)*kl+(1-hh)**2*l2
symbolic("PS_divided_difference_positive_geometry", T0-l2, j2/(hh*(1-hh)))
out["PS_power_counting"] = {
    "single_small_momentum": "rho^(-1-2|Re eta|); epsilon<1/2 with margin",
    "joint_K_L_or_m_L": "rho^(-3-2|Re eta|) in 2D dimensions; 4Re epsilon+2|Re eta|<1",
    "soft_extension_UV": "epsilon>0 and Re(epsilon+eta)>0",
    "uniform_joint_width_corner_scaling": "delta^(1/2-2Re epsilon-|Re eta|)",
    "status": "Validated with the explicit fixed-positive-width-ratio sector majorants written in audit_notes.tex. This proof is additional to, and does not follow merely from, the massless degree test.",
}

lr, sr, theta = s.symbols("l s theta", positive=True)
symbolic("uniform_width_remainder_inequality_certificate",
         2*(lr**2+sr**2)-lr*(lr+sr), (lr-sr/2)**2+7*sr**2/4)
joint_degree = s.expand(2*D-4-2*theta).subs(D, 2-2*eps)
symbolic("uniform_nested_sector_radial_degree", joint_degree, -4*eps-2*theta)
out["PS_uniform_majorants"] = {
    "width_path": "delta>0; zeta=kappa*delta with kappa in a fixed compact positive interval",
    "eta_buffer": "|Re eta|<theta<Re epsilon; 4Re epsilon+2theta<1",
    "L_less_r": "r^-2 * L^(-1-2theta)",
    "r_less_L": "r^(-1-2theta)*L^-2+r^-1*L^(-2-2theta)",
    "width_subsectors": ["sqrt(delta)<=L<r", "L<sqrt(delta)<r", "L<r<=sqrt(delta)"],
    "hard_width_mismatch": "delta/r^2 <= sqrt(delta)/r when sqrt(delta)<r",
    "third_subsector": "Both full and soft-extension kernels <= const*r^(-3-2theta), which is <= r^-2*L^(-1-2theta)",
    "joint_radial_degree": str(joint_degree),
    "extra_diagonal": "a=|K-L|<<rho: a^-1*rho^(-2-2theta), angular integral converges for D>1",
    "UV": "single-loop rho^(-1-2epsilon+2theta), simultaneous rho^(-1-4epsilon+2theta)",
    "consequence": "Uniform causal-width convergence and eta differentiation for the explicitly L-subtracted four-longitudinal master, at q!=0 and interior fractions; no arbitrary-width-path or full-family assertion.",
}

out["status"] = "PASS"
out["check_count"] = len(out["checks"])
(HERE / "audit_checks.json").write_text(json.dumps(out, indent=2)+"\n")
print("PASS:", len(out["checks"]), "independent continuation-audit checks.", flush=True)
