#!/usr/bin/env python3
"""Feynman rules used in item 2, in closed form; exact arithmetic.

Conventions (Peskin-Schroeder): metric (+,-,-,-), all momenta incoming at a vertex, epsilon^{0123} = +1
(upper indices). Every tensor below carries upper Lorentz indices; contractions lower one index with
the metric.

Vertices, with the factors of i and of the couplings that are dropped in the reduced rules used for
the diagrams (see 'reduced' below):

  QCD three-gluon    g f^{abc} V3^{mu nu rho}(k1,k2,k3),
                     V3 = g^{mu nu}(k1-k2)^rho + g^{nu rho}(k2-k3)^mu + g^{rho mu}(k3-k1)^nu
  QCD four-gluon     -i g^2 [f^{abe}f^{cde}(g^{mu rho}g^{nu sigma} - g^{mu sigma}g^{nu rho})
                           + f^{ace}f^{bde}(g^{mu nu}g^{rho sigma} - g^{mu sigma}g^{nu rho})
                           + f^{ade}f^{bce}(g^{mu nu}g^{rho sigma} - g^{mu rho}g^{nu sigma})]
  L_H = -(c_H/4) H G^a_{mu nu} G^{a mu nu}:
     H g g            i c_H delta^{ab} V2H^{mu nu}(k1,k2),  V2H = (k1.k2) g^{mu nu} - k2^mu k1^nu
     H g g g          c_H g f^{abc} V3^{mu nu rho}(k1,k2,k3)          (the QCD structure)
  L_A = -(c_A/4) A G^a_{mu nu} Gdual^{a mu nu},  Gdual^{mu nu} = (1/2) eps^{mu nu rho sigma} G_{rho sigma}:
     A g g            i c_A delta^{ab} V2A^{nu1 nu2}(k1,k2),  V2A = eps^{mu nu1 rho nu2} k1_mu k2_rho
     A g g g          c_A g f^{abc} V3A^{nu1 nu2 nu3},  V3A = -eps^{mu nu1 nu2 nu3} (k1+k2+k3)_mu
     (no A g g g g vertex: the four-field term of G Gdual vanishes by the Jacobi identity)
  gluon propagator   -i delta^{ab} N^{mu nu}(p) / p^2 with
     Feynman          N = g
     covariant xi     N = g - (1-xi) p p / p^2
     axial n.A = 0    N = g - (n p + p n)/(n.p) + n^2 p p/(n.p)^2   (light-cone gauge: n^2 = 0)

lagrangian.py derives every vertex above from the Lagrangian and compares (exact).

Reduced rules (used for the diagrams): drop the factor i of H g g and A g g, the factor -i of each
propagator and of the four-gluon vertex, and the couplings g, c_H, c_A. In every sum of diagrams
formed in item 2 the diagrams have the same number of four-gluon vertices and the same value of
(number of two-gluon effective vertices) - (number of propagators), so the dropped phases and
couplings are a common factor (diagrams.py checks this count for every sum).
"""
import itertools
from fractions import Fraction as F

import numpy as np

ETA = (1, -1, -1, -1)


def dot(u, v):
    return u[0] * v[0] - u[1] * v[1] - u[2] * v[2] - u[3] * v[3]


def lower(v):
    return tuple(e * c for e, c in zip(ETA, v))


def add(*vs):
    return tuple(sum(c) for c in zip(*vs))


def neg(v):
    return tuple(-c for c in v)


def scale(s, v):
    return tuple(s * c for c in v)


def sud(a, c, px, py):
    """a p1 + c p2 + perp with p1 = (1,0,0,1), p2 = (1,0,0,-1)"""
    return (a + c, px, py, a - c)


def metric():
    T = np.zeros((4, 4), dtype=object)
    for m in range(4):
        T[m][m] = ETA[m]
    return T


def _eps():
    T = np.zeros((4, 4, 4, 4), dtype=object)
    for perm in itertools.permutations(range(4)):
        sign = 1
        for i in range(4):
            for j in range(i + 1, 4):
                if perm[i] > perm[j]:
                    sign = -sign
        T[perm] = sign
    return T


EPS = _eps()


def V3(p, q, r):
    """g^{mn}(p-q)^o + g^{no}(q-r)^m + g^{om}(r-p)^n"""
    T = np.zeros((4, 4, 4), dtype=object)
    d1, d2, d3 = add(p, neg(q)), add(q, neg(r)), add(r, neg(p))
    for a in range(4):
        e = ETA[a]
        for o in range(4):
            T[a][a][o] += e * d1[o]
            T[o][a][a] += e * d2[o]
            T[a][o][a] += e * d3[o]
    return T


def V2H(k1, k2):
    T = np.zeros((4, 4), dtype=object)
    kk = dot(k1, k2)
    for m in range(4):
        T[m][m] += kk * ETA[m]
        for n in range(4):
            T[m][n] -= k2[m] * k1[n]
    return T


def V2A(k1, k2):
    l1, l2 = lower(k1), lower(k2)
    T = np.zeros((4, 4), dtype=object)
    for n1 in range(4):
        for n2 in range(4):
            T[n1][n2] = sum(EPS[m][n1][r][n2] * l1[m] * l2[r] for m in range(4) for r in range(4) if EPS[m][n1][r][n2])
    return T


def V3A(k1, k2, k3):
    ls = lower(add(k1, k2, k3))
    T = np.zeros((4, 4, 4), dtype=object)
    for a in range(4):
        for b in range(4):
            for c in range(4):
                T[a][b][c] = -sum(EPS[m][a][b][c] * ls[m] for m in range(4) if EPS[m][a][b][c])
    return T


def V4(which):
    """Lorentz structure 'which' of the four-gluon vertex (slots mu, nu, rho, sigma), upper indices;
    its colour partner is COLOUR4[which]"""
    T = np.zeros((4, 4, 4, 4), dtype=object)
    for m in range(4):
        for n in range(4):
            a, b = ETA[m], ETA[n]
            if which == 0:          # g^{mu rho} g^{nu sigma} - g^{mu sigma} g^{nu rho}
                T[m][n][m][n] += a * b
                T[m][n][n][m] -= a * b
            elif which == 1:        # g^{mu nu} g^{rho sigma} - g^{mu sigma} g^{nu rho}
                T[m][m][n][n] += a * b
                T[m][n][n][m] -= a * b
            else:                   # g^{mu nu} g^{rho sigma} - g^{mu rho} g^{nu sigma}
                T[m][m][n][n] += a * b
                T[m][n][m][n] -= a * b
    return T


COLOUR4 = {0: ((0, 1), (2, 3)), 1: ((0, 2), (1, 3)), 2: ((0, 3), (1, 2))}     # f^{s_i s_j e} f^{s_k s_l e}


def effective(model, k1, k2, k3=None):
    """reduced effective vertex: two gluons (k3 None) or three"""
    if k3 is None:
        return V2H(k1, k2) if model == 'H' else V2A(k1, k2)
    return V3(k1, k2, k3) if model == 'H' else V3A(k1, k2, k3)


# ---------------------------------------------------------------------------------------------
# propagator numerators (reduced, upper indices) and their scalar denominators
# ---------------------------------------------------------------------------------------------
class Gauge:
    """name, kind ('feynman', 'covariant', 'axial'), parameter (xi or the vector n)"""

    def __init__(self, name, kind, param=None):
        self.name, self.kind, self.param = name, kind, param

    def numerator(self, p):
        """polynomial numerator: N(p) times extra(p) (see 'extra')"""
        T = np.zeros((4, 4), dtype=object)
        if self.kind == 'feynman':
            for m in range(4):
                T[m][m] = ETA[m]
            return T
        if self.kind == 'covariant':
            xi = self.param
            pp = dot(p, p)
            for m in range(4):
                T[m][m] += ETA[m] * pp
                for n in range(4):
                    T[m][n] -= (1 - xi) * p[m] * p[n]
            return T
        n = self.param
        npd, nn = dot(n, p), dot(n, n)
        for m in range(4):
            T[m][m] += ETA[m] * npd * npd
            for k in range(4):
                T[m][k] += -(n[m] * p[k] + p[m] * n[k]) * npd + nn * p[m] * p[k]
        return T

    def extra(self, p):
        """the scalar that the polynomial numerator carries in addition to N: p^2 (covariant),
        (n.p)^2 (axial), 1 (Feynman); the propagator is numerator / (p^2 extra)"""
        if self.kind == 'feynman':
            return 1
        if self.kind == 'covariant':
            return dot(p, p)
        npd = dot(self.param, p)
        return npd * npd

    def degree(self):
        """degree of the polynomial numerator in the momentum"""
        return 0 if self.kind == 'feynman' else 2


GAUGES = [Gauge('feynman', 'feynman'),
          Gauge('covariant xi=3', 'covariant', 3),
          Gauge('axial n=p1+p2', 'axial', (2, 0, 0, 0)),
          Gauge('light-cone n=(5,3,4,0)', 'axial', (5, 3, 4, 0))]


# ---------------------------------------------------------------------------------------------
# colour: structure constants of su(2) and so(5) with integer entries
# ---------------------------------------------------------------------------------------------
def su2():
    f = np.zeros((3, 3, 3), dtype=object)
    for perm in itertools.permutations(range(3)):
        sign = 1
        for i in range(3):
            for j in range(i + 1, 3):
                if perm[i] > perm[j]:
                    sign = -sign
        f[perm] = sign
    return f


def so(n):
    """f^{abc} of so(n) in the basis E_ij (i<j), (E_ij)_kl = d_ik d_jl - d_il d_jk, with
    [T^a, T^b] = f^{abc} T^c; totally antisymmetric integers"""
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    def mat(p):
        i, j = p
        M = np.zeros((n, n), dtype=object)
        M[i][j], M[j][i] = 1, -1
        return M
    gens = [mat(p) for p in pairs]
    d = len(gens)
    f = np.zeros((d, d, d), dtype=object)
    for a in range(d):
        for b in range(d):
            C = gens[a].dot(gens[b]) - gens[b].dot(gens[a])
            for c in range(d):
                # tr(T^c T^c) = -2 for every generator
                f[a][b][c] = -sum(C[i][j] * gens[c][j][i] for i in range(n) for j in range(n)) // 2
    return f


def check_structure_constants(f):
    d = f.shape[0]
    for a, b, c in itertools.product(range(d), repeat=3):
        if f[a][b][c] != -f[b][a][c] or f[a][b][c] != -f[a][c][b]:
            raise ArithmeticError('f not totally antisymmetric')
    for a, b, c, e in itertools.product(range(d), repeat=4):
        jac = sum(f[a][b][x] * f[x][c][e] + f[b][c][x] * f[x][a][e] + f[c][a][x] * f[x][b][e] for x in range(d))
        if jac:
            raise ArithmeticError('Jacobi identity fails')
    return True


ALGEBRAS = {'su(2)': su2(), 'so(5)': so(5)}


if __name__ == '__main__':
    for name, f in ALGEBRAS.items():
        print(name, 'dimension', f.shape[0], 'antisymmetric and Jacobi:', check_structure_constants(f))
