#!/usr/bin/env python3
"""Exact Ward identities for the effective vertices of H G G and A G Gdual, with off-shell legs.

The far-end subsystem. Gluons k (colour a, index alpha) and r (b, beta) enter the hard vertex H1
off shell; a third gluon l (c, rho) is attached to the subsystem {k, r, H1} in the four ways
    F_k  l attaches to k:   QCD vertex (k, l, -(k+l)), propagator k+l, V2(k+l, r)
    F_r  l attaches to r:   QCD vertex (r, l, -(r+l)), propagator r+l, V2(k, r+l)
    F_c  contact:           V3(k, r, l) of the effective vertex
    F_t  tip:               QCD vertex (k, r, -(k+r)), propagator k+r, V2(k+r, l)
F = F_k + F_r + F_c + F_t, with the reduced rules of rules.py, explicit colour (su(2), so(5)) and the
gluon propagators of the gauge. With Pi(p)^{mu nu} = p^2 g^{mu nu} - p^mu p^nu and D(p) the
propagator (numerator over denominators), the identities checked are

  (W1) k1_mu V2^{mu nu}(k1,k2) = 0 = V2^{mu nu}(k1,k2) k2_nu                       (H and A)
  (W2) k3_rho V3X^{mu nu rho}(k1,k2,k3) = V2X^{mu nu}(k1,k2+k3) - V2X^{mu nu}(k1+k3,k2)   (X = H, A;
       no momentum conservation; V3X is cyclic, so the same holds for every leg)
  (W3) k3_rho V3^{mu nu rho}(k1,k2,k3) = Pi^{mu nu}(k2) - Pi^{mu nu}(k1)  for k1+k2+k3 = 0   (QCD)
  (W4) Pi(p) D(p) V2(p, q) = V2(p, q) in every gauge (the gauge terms of D contract into a
       transverse leg)
  (W5) soft:      l_rho F^{alpha beta rho} = R^{alpha beta},
       R = f^{abc} [ Pi(r) D(r+l) V2(k, r+l) - Pi(k) D(k+l) V2(k+l, r) ]
       (index structure: Pi(r) carries beta, Pi(k) carries alpha); written out in Feynman or
       covariant gauge,
       R = f^{abc} [ (r^2 V2^{alpha beta}(k,r+l) - r^beta ((k.l) r^alpha - (k.r) l^alpha)) / (r+l)^2
                   - (k^2 V2^{alpha beta}(k+l,r) - k^alpha ((l.r) k^beta - (k.r) l^beta)) / (k+l)^2 ]  (H)
  (W6) collinear: k_alpha F = f^{abc} [ Pi(l) D(k+l) V2(k+l, r) - Pi(r) D(k+r) V2(k+r, l) ],
                  r_beta  F = f^{abc} [ Pi(k) D(k+r) V2(k+r, l) - Pi(l) D(r+l) V2(k, r+l) ]
  (W7) double:    k_alpha r_beta F = 0
  (W8) splitting: (-k)_alpha V3^{mu alpha nu}(p1, -k, -kb) eps_mu(p1) = -Pi^{nu mu}(kb) eps_mu
       for p1^2 = 0, eps.p1 = 0, p1 = k + kb (the inverse propagator of the other daughter)
  (W9) eikonal far end: E = f^{acb} [ k^rho / (k.l) - r^rho / (r.l) ] V2(k, r) (the soft limit of
       F_k + F_r with T_k + T_r = 0) satisfies l_rho E = 0 exactly

at random rational momenta, for H and A, the colour algebras su(2) and so(5), and the gauges of
rules.GAUGES plus a second covariant gauge and a second time-like axial gauge.

    python3 ward.py [OUTPUT.json]
"""
import itertools
import random
import sys
from fractions import Fraction as F

import numpy as np

import rules as RU

EXTRA_GAUGES = [RU.Gauge('covariant xi=-1/2', 'covariant', F(-1, 2)), RU.Gauge('axial n=3p1+2p2', 'axial', (5, 0, 0, 1))]


def lowered_axis(T, axis):
    shape = [1] * T.ndim
    shape[axis] = 4
    return T * np.array(RU.ETA, dtype=object).reshape(shape)


def mcontract(A, ax_a, B, ax_b):
    """contract axis ax_a of A with axis ax_b of B through the metric"""
    return np.tensordot(lowered_axis(A, ax_a), B, axes=([ax_a], [ax_b]))


def vcontract(T, v, axis):
    """contract axis of T with the vector v (upper index) through the metric"""
    return np.tensordot(lowered_axis(T, axis), np.array(v, dtype=object), axes=([axis], [0]))


def Pi(p):
    T = np.zeros((4, 4), dtype=object)
    pp = RU.dot(p, p)
    for m in range(4):
        T[m][m] += RU.ETA[m] * pp
        for n in range(4):
            T[m][n] -= p[m] * p[n]
    return T


def prop(gauge, p):
    """D(p): numerator / (p^2 extra), exact Fractions"""
    den = RU.dot(p, p) * gauge.extra(p)
    return gauge.numerator(p) * F(1, 1) / den


def V2(model, a, b):
    return RU.effective(model, a, b)


def V3X(model, a, b, c):
    return RU.effective(model, a, b, c)


def far_end_lorentz(model, gauge, K, r, l, drop=()):
    """Lorentz parts (axes alpha, beta, rho) of the four diagrams"""
    out = {}
    m_kl, m_rl, m_kr = RU.add(K, l), RU.add(r, l), RU.add(K, r)
    if 'k' not in drop:
        A = RU.V3(K, l, RU.neg(m_kl))                                  # (alpha, rho, sigma)
        A = mcontract(A, 2, prop(gauge, m_kl), 0)                      # (alpha, rho, sigma')
        A = mcontract(A, 2, V2(model, m_kl, r), 0)                     # (alpha, rho, beta)
        out['k'] = np.transpose(A, (0, 2, 1))
    if 'r' not in drop:
        A = RU.V3(r, l, RU.neg(m_rl))                                  # (beta, rho, sigma)
        A = mcontract(A, 2, prop(gauge, m_rl), 0)                      # (beta, rho, sigma')
        A = mcontract(A, 2, V2(model, K, m_rl), 1)                     # (beta, rho, alpha)
        out['r'] = np.transpose(A, (2, 0, 1))
    if 'c' not in drop:
        out['c'] = V3X(model, K, r, l)                                 # (alpha, beta, rho)
    if 't' not in drop:
        A = RU.V3(K, r, RU.neg(m_kr))                                  # (alpha, beta, sigma)
        A = mcontract(A, 2, prop(gauge, m_kr), 0)
        A = mcontract(A, 2, V2(model, m_kr, l), 0)                     # (alpha, beta, rho)
        out['t'] = A
    return out


def far_end_colour(f, wrong_contact=False):
    """colour tensors (a, b, c) of the four diagrams, by explicit contraction of the vertex colour
    tensors: F_k f^{a c e} delta^{e b}; F_r f^{b c e} delta^{a e}; F_c f^{a b c}; F_t f^{a b e} delta^{e c}"""
    d = f.shape[0]
    delta = np.eye(d, dtype=object)
    Ck = np.einsum('ace,eb->abc', f, delta)
    Cr = np.einsum('bce,ae->abc', f, delta)
    Cc = f.copy() * (-1 if wrong_contact else 1)
    Ct = np.einsum('abe,ec->abc', f, delta)
    return {'k': Ck, 'r': Cr, 'c': Cc, 't': Ct}


def far_end(model, gauge, f, K, r, l, drop=(), wrong_contact=False, lorentz_override=None):
    """F^{(a alpha)(b beta)(c rho)} as an array of shape (d, d, d, 4, 4, 4)"""
    L = far_end_lorentz(model, gauge, K, r, l, drop)
    if lorentz_override:
        L.update(lorentz_override(K, r, l))
    C = far_end_colour(f, wrong_contact)
    d = f.shape[0]
    total = np.zeros((d, d, d, 4, 4, 4), dtype=object)
    for key, Lt in L.items():
        total = total + np.multiply.outer(C[key], Lt)
    return total


def R_soft(model, gauge, f, K, r, l):
    """f^{abc} [ Pi(r) D(r+l) V2(K, r+l) - Pi(K) D(K+l) V2(K+l, r) ], axes (alpha, beta)"""
    m_kl, m_rl = RU.add(K, l), RU.add(r, l)
    t1 = mcontract(mcontract(Pi(r), 1, prop(gauge, m_rl), 0), 1, V2(model, K, m_rl), 1)     # (beta, alpha)
    t1 = np.transpose(t1, (1, 0))
    t2 = mcontract(mcontract(Pi(K), 1, prop(gauge, m_kl), 0), 1, V2(model, m_kl, r), 0)     # (alpha, beta)
    return np.multiply.outer(f, t1 - t2)


def R_soft_explicit_H(f, K, r, l):
    """the written-out form of (W5) for H in Feynman or covariant gauge"""
    m_kl, m_rl = RU.add(K, l), RU.add(r, l)
    V_a, V_b = RU.V2H(K, m_rl), RU.V2H(m_kl, r)
    T = np.zeros((4, 4), dtype=object)
    kl, kr, lr = RU.dot(K, l), RU.dot(K, r), RU.dot(l, r)
    for al in range(4):
        for be in range(4):
            t1 = (RU.dot(r, r) * V_a[al][be] - r[be] * (kl * r[al] - kr * l[al])) / F(RU.dot(m_rl, m_rl))
            t2 = (RU.dot(K, K) * V_b[al][be] - K[al] * (lr * K[be] - kr * l[be])) / F(RU.dot(m_kl, m_kl))
            T[al][be] = t1 - t2
    return np.multiply.outer(f, T)


def R_collinear_k(model, gauge, f, K, r, l):
    """f^{abc} [ Pi(l) D(K+l) V2(K+l, r) - Pi(r) D(K+r) V2(K+r, l) ], axes (beta, rho)"""
    m_kl, m_kr = RU.add(K, l), RU.add(K, r)
    t1 = mcontract(mcontract(Pi(l), 1, prop(gauge, m_kl), 0), 1, V2(model, m_kl, r), 0)     # (rho, beta)
    t2 = mcontract(mcontract(Pi(r), 1, prop(gauge, m_kr), 0), 1, V2(model, m_kr, l), 0)     # (beta, rho)
    return np.multiply.outer(f, np.transpose(t1, (1, 0)) - t2)


def R_collinear_r(model, gauge, f, K, r, l):
    """f^{abc} [ Pi(K) D(K+r) V2(K+r, l) - Pi(l) D(r+l) V2(K, r+l) ], axes (alpha, rho)"""
    m_rl, m_kr = RU.add(r, l), RU.add(K, r)
    t1 = mcontract(mcontract(Pi(K), 1, prop(gauge, m_kr), 0), 1, V2(model, m_kr, l), 0)     # (alpha, rho)
    t2 = mcontract(mcontract(Pi(l), 1, prop(gauge, m_rl), 0), 1, V2(model, K, m_rl), 1)     # (rho, alpha)
    return np.multiply.outer(f, t1 - np.transpose(t2, (1, 0)))


def eikonal_far_end(f, model, K, r, l):
    d = f.shape[0]
    C = np.einsum('ace,eb->abc', f, np.eye(d, dtype=object))            # f^{acb}
    V = V2(model, K, r)
    T = np.zeros((4, 4, 4), dtype=object)
    for al, be, rho in itertools.product(range(4), repeat=3):
        T[al][be][rho] = (F(K[rho]) / RU.dot(K, l) - F(r[rho]) / RU.dot(r, l)) * V[al][be]
    return np.multiply.outer(C, T)


def rnd(rng):
    return tuple(F(rng.randint(-60, 60), rng.randint(1, 11)) for _ in range(4))


def check_vertices(rng, samples):
    out = []
    for _ in range(samples):
        k1, k2, k3 = rnd(rng), rnd(rng), rnd(rng)
        for model in ('H', 'A'):
            V = V2(model, k1, k2)
            out.append(('W1 transverse', model, not np.any(vcontract(V, k1, 0)) and not np.any(vcontract(V, k2, 1))))
            lhs = vcontract(V3X(model, k1, k2, k3), k3, 2)
            rhs = V2(model, k1, RU.add(k2, k3)) - V2(model, RU.add(k1, k3), k2)
            out.append(('W2 effective vertex', model, np.array_equal(lhs, rhs)))
            # cyclic: V3X(k1,k2,k3)^{abc} = V3X(k2,k3,k1)^{bca}
            out.append(('W2 cyclic', model, np.array_equal(V3X(model, k1, k2, k3), np.transpose(V3X(model, k2, k3, k1), (2, 0, 1)))))
        m3 = RU.neg(RU.add(k1, k2))
        lhs = vcontract(RU.V3(k1, k2, m3), m3, 2)
        out.append(('W3 QCD vertex', '-', np.array_equal(lhs, Pi(k2) - Pi(k1))))
        for g in RU.GAUGES + EXTRA_GAUGES:
            for model in ('H', 'A'):
                lhs = mcontract(mcontract(Pi(k1), 1, prop(g, k1), 0), 1, V2(model, k1, k2), 0)
                out.append(('W4 Pi D V2 = V2', f'{model} {g.name}', np.array_equal(lhs, V2(model, k1, k2) * F(1))))
        # W8 splitting: p1 light-like, eps transverse to p1
        p1 = (F(1), F(0), F(0), F(1))
        eps = (F(0), F(rng.randint(-9, 9)), F(rng.randint(-9, 9)), F(0))
        kk = rnd(rng)
        kb = RU.add(p1, RU.neg(kk))
        lhs = vcontract(vcontract(RU.V3(p1, RU.neg(kk), RU.neg(kb)), eps, 0), RU.neg(kk), 0)     # (nu)
        rhs = -vcontract(Pi(kb), eps, 1)
        out.append(('W8 splitting', '-', np.array_equal(lhs, rhs)))
    return out


def check_far_end(rng, samples, algebras=None):
    out = []
    algebras = algebras or RU.ALGEBRAS
    for _ in range(samples):
        K, r, l = rnd(rng), rnd(rng), rnd(rng)
        for aname, f in algebras.items():
            for g in RU.GAUGES + EXTRA_GAUGES:
                for model in ('H', 'A'):
                    tag = f'{model} {aname} {g.name}'
                    Fe = far_end(model, g, f, K, r, l)
                    lhs = vcontract(Fe, l, 5)
                    out.append(('W5 soft', tag, np.array_equal(lhs, R_soft(model, g, f, K, r, l))))
                    if model == 'H' and g.kind != 'axial':
                        out.append(('W5 soft, written out', tag, np.array_equal(lhs, R_soft_explicit_H(f, K, r, l))))
                    lk = vcontract(Fe, K, 3)                                  # (a, b, c, beta, rho)
                    out.append(('W6 collinear k', tag, np.array_equal(lk, R_collinear_k(model, g, f, K, r, l))))
                    lr = vcontract(Fe, r, 4)                                  # (a, b, c, alpha, rho)
                    out.append(('W6 collinear r', tag, np.array_equal(lr, R_collinear_r(model, g, f, K, r, l))))
                    lkr = vcontract(vcontract(Fe, K, 3), r, 3)
                    out.append(('W7 double', tag, not np.any(lkr)))
            for model in ('H', 'A'):
                E = eikonal_far_end(f, model, K, r, l)
                out.append(('W9 eikonal far end', f'{model} {aname}', not np.any(vcontract(E, l, 5))))
    return out


def main(out_path=None, samples=4):
    rng = random.Random(20261120)
    res = check_vertices(rng, samples) + check_far_end(rng, samples)
    bad = [r for r in res if not r[2]]
    from collections import Counter
    summary = Counter(r[0] for r in res)
    if bad:
        raise ArithmeticError(f'Ward identities fail: {bad[:5]}')
    for k, v in summary.items():
        print(f'  {k}: {v} exact checks passed')
    if out_path:
        import common2
        common2.write_json(out_path, {'checks': dict(summary), 'cases': sorted({f'{r[0]} | {r[1]}' for r in res}), 'failures': []})
    return res


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else None)
