#!/usr/bin/env python3
"""Derivation of the vertices of rules.py from the Lagrangian, by brute force, in exact arithmetic.

The gauge field is replaced by a sum of plane waves, one per external leg j,
    A^a_mu(x) = sum_j eps_{j mu} c_j^a exp(-i k_j.x)        (incoming momentum k_j),
so that d_nu A^a_mu -> sum_j (-i k_{j nu}) eps_{j mu} c_j^a. The field strength
    G^a_{mu nu} = d_mu A^a_nu - d_nu A^a_mu + g f^{abc} A^b_mu A^c_nu      (g = 1)
is expanded into its parts with one and two legs. For an n-point vertex the part of the Lagrangian
that contains every leg exactly once, times i, is the Feynman rule contracted with eps_j and c_j:
    i L[1..n] = Gamma^{mu1..mun}_{a1..an} eps_{1 mu1} c_1^{a1} ... eps_{n mun} c_n^{an}.
This is compared, for random rational eps_j, c_j, k_j (no momentum conservation is assumed by either
side), with the closed forms of rules.py, for

    L_YM = -(1/4) G^a_{mu nu} G^{a mu nu}            three- and four-gluon vertices
    L_H  = -(1/4) H  G^a_{mu nu} G^{a mu nu}         H g g, H g g g          (c_H = 1, H -> 1)
    L_A  = -(1/4) A  G^a_{mu nu} Gdual^{a mu nu}     A g g, A g g g, and A g g g g = 0
           Gdual^{a mu nu} = (1/2) eps^{mu nu rho sigma} G^a_{rho sigma}

with the colour algebras su(2) and so(5). Numbers are Gaussian rationals (exact).

    python3 lagrangian.py
"""
import itertools
import random
from fractions import Fraction as F

import numpy as np

import rules as RU


class GQ:
    """Gaussian rational re + i im"""
    __slots__ = ('re', 'im')

    def __init__(self, re=0, im=0):
        self.re, self.im = F(re), F(im)

    def __add__(self, o):
        o = o if isinstance(o, GQ) else GQ(o)
        return GQ(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, o):
        o = o if isinstance(o, GQ) else GQ(o)
        return GQ(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return GQ(o) - self

    def __mul__(self, o):
        o = o if isinstance(o, GQ) else GQ(o)
        return GQ(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def __neg__(self):
        return GQ(-self.re, -self.im)

    def __eq__(self, o):
        o = o if isinstance(o, GQ) else GQ(o)
        return self.re == o.re and self.im == o.im

    def __repr__(self):
        return f'({self.re}{"+" if self.im >= 0 else ""}{self.im}i)'


I = GQ(0, 1)


def field_strength(legs, f):
    """{frozenset of legs: array G[a][mu][nu]} (lower Lorentz indices); legs: list of (eps, c, k)"""
    d = f.shape[0]
    out = {}
    for j, (eps, c, k) in enumerate(legs):
        el, kl = RU.lower(eps), RU.lower(k)
        G = np.empty((d, 4, 4), dtype=object)
        for a in range(d):
            for m in range(4):
                for n in range(4):
                    G[a][m][n] = (-I) * (kl[m] * el[n] - kl[n] * el[m]) * c[a]
        out[frozenset([j])] = G
    for j, l in itertools.permutations(range(len(legs)), 2):
        (e1, c1, _), (e2, c2, _) = legs[j], legs[l]
        e1l, e2l = RU.lower(e1), RU.lower(e2)
        key = frozenset([j, l])
        G = out.get(key)
        if G is None:
            G = np.empty((d, 4, 4), dtype=object)
            for idx in np.ndindex(G.shape):
                G[idx] = GQ(0)
        for a in range(d):
            fc = sum(f[a][b][cc] * c1[b] * c2[cc] for b in range(d) for cc in range(d))
            if fc == 0:
                continue
            for m in range(4):
                for n in range(4):
                    G[a][m][n] = G[a][m][n] + fc * e1l[m] * e2l[n]
        out[key] = G
    return out


def splits(n):
    allset = frozenset(range(n))
    for r in range(1, n):
        for S1 in itertools.combinations(range(n), r):
            S1 = frozenset(S1)
            yield S1, allset - S1


def lagrangian_GG(legs, f, dual=False):
    """the part of -(1/4) G G (or -(1/4) G Gdual) with every leg once"""
    G = field_strength(legs, f)
    d = f.shape[0]
    total = GQ(0)
    for S1, S2 in splits(len(legs)):
        if S1 not in G or S2 not in G:
            continue
        A, B = G[S1], G[S2]
        for a in range(d):
            if not dual:
                for m in range(4):
                    for n in range(4):
                        total = total + A[a][m][n] * B[a][m][n] * (RU.ETA[m] * RU.ETA[n])
            else:
                for m, n, r, s in itertools.permutations(range(4)):
                    total = total + A[a][m][n] * B[a][r][s] * (F(RU.EPS[m][n][r][s], 2))
    return total * F(-1, 4)


def contract_closed(T, legs):
    """Gamma^{mu1..} eps_{1 mu1} ..."""
    els = [RU.lower(e) for e, _, _ in legs]
    val = 0
    for idx in itertools.product(range(4), repeat=len(legs)):
        v = T[idx]
        if v == 0:
            continue
        p = v
        for j, m in enumerate(idx):
            p = p * els[j][m]
        val += p
    return val


def colour(f, cs, struct):
    d = f.shape[0]
    if struct == 'delta':
        return sum(cs[0][a] * cs[1][a] for a in range(d))
    if struct == 'f':
        return sum(f[a][b][c] * cs[0][a] * cs[1][b] * cs[2][c] for a in range(d) for b in range(d) for c in range(d))
    raise ValueError(struct)


def colour4(f, cs, which):
    (i, j), (k, l) = RU.COLOUR4[which]
    d = f.shape[0]
    return sum(f[a][b][e] * f[c][dd][e] * cs[i][a] * cs[j][b] * cs[k][c] * cs[l][dd]
               for a in range(d) for b in range(d) for c in range(d) for dd in range(d) for e in range(d))


def random_legs(rng, n, d):
    r = lambda: F(rng.randint(-50, 50), rng.randint(1, 13))
    return [(tuple(r() for _ in range(4)), tuple(r() for _ in range(d)), tuple(r() for _ in range(4))) for _ in range(n)]


def check(seed=1, samples=3):
    results = []
    for aname, f in RU.ALGEBRAS.items():
        d = f.shape[0]
        rng = random.Random(seed)
        for s in range(samples):
            legs2, legs3, legs4 = random_legs(rng, 2, d), random_legs(rng, 3, d), random_legs(rng, 4, d)
            ks = lambda legs: [k for _, _, k in legs]
            cs = lambda legs: [c for _, c, _ in legs]
            # QCD three-gluon: g f V3
            lhs = I * lagrangian_GG(legs3, f)
            rhs = colour(f, cs(legs3), 'f') * contract_closed(RU.V3(*ks(legs3)), legs3)
            results.append(('QCD ggg', aname, lhs == GQ(rhs)))
            # QCD four-gluon: -i [f f (g g - g g) + ...]
            lhs = I * lagrangian_GG(legs4, f)
            rhs = sum(colour4(f, cs(legs4), w) * contract_closed(RU.V4(w), legs4) for w in range(3))
            results.append(('QCD gggg', aname, lhs == (-I) * rhs))
            # H g g: i delta V2H
            lhs = I * lagrangian_GG(legs2, f)
            rhs = colour(f, cs(legs2), 'delta') * contract_closed(RU.V2H(*ks(legs2)), legs2)
            results.append(('H gg', aname, lhs == I * rhs))
            # H g g g: f V3 (same as QCD)
            lhs = I * lagrangian_GG(legs3, f)
            rhs = colour(f, cs(legs3), 'f') * contract_closed(RU.V3(*ks(legs3)), legs3)
            results.append(('H ggg', aname, lhs == GQ(rhs)))
            # A g g: i delta V2A
            lhs = I * lagrangian_GG(legs2, f, dual=True)
            rhs = colour(f, cs(legs2), 'delta') * contract_closed(RU.V2A(*ks(legs2)), legs2)
            results.append(('A gg', aname, lhs == I * rhs))
            # A g g g: f V3A
            lhs = I * lagrangian_GG(legs3, f, dual=True)
            rhs = colour(f, cs(legs3), 'f') * contract_closed(RU.V3A(*ks(legs3)), legs3)
            results.append(('A ggg', aname, lhs == GQ(rhs)))
            # A g g g g = 0
            lhs = I * lagrangian_GG(legs4, f, dual=True)
            results.append(('A gggg = 0', aname, lhs == GQ(0)))
    bad = [r for r in results if not r[2]]
    if bad:
        raise ArithmeticError(f'vertex rules disagree with the Lagrangian: {bad}')
    return results


if __name__ == '__main__':
    res = check()
    from collections import Counter
    print('vertices derived from the Lagrangian and equal to the closed forms:', dict(Counter((r[0], r[1]) for r in res)))
