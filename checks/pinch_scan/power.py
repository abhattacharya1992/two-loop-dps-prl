#!/usr/bin/env python3
"""Pointwise leading power of the two-loop graphs of g g -> H H about the DPS configuration, with
the numerators of the Feynman rules (note, Sec. 5).

Graphs: the box plus one gluon line (graphs.py), with three- and four-gluon vertices and the
effective vertices H g g, H g g g of -(c/4) H G^a_{mu nu} G^{a mu nu}; Feynman gauge. Colour is left
out: a graph is counted with each Lorentz structure of a four-gluon vertex separately, so that the
result is an upper bound on its leading behaviour.

Momenta are Sudakov-decomposed, v = v+ p1 + v- p2 + v_perp, with p1 = (1,0,0,1), p2 = (1,0,0,-1)
(s = 4), Q1 = x p1 + y p2 + q_perp, |q_perp| = lambda. A region is a pair of scalings for the two
loop momenta K (momentum of the line k where it enters H1) and L (the new line):

  K:  dps     x p1 + (lambda^2, lambda^2, lambda)            all four box lines at virtuality lambda^2
      dps_hc  x p1 + (lambda, lambda, lambda^(1/2))          the same pinch at virtuality lambda
      c1      (alpha, lambda^2, lambda), alpha free          collinear to p1, fraction not fixed
      c2      (lambda^2, beta, lambda)
      hard    (1, 1, 1)
      soft    (lambda, lambda, lambda)
  L:  hard; c1, c2 (both signs of the fraction); hc1, hc2 (virtuality lambda); soft (1,1,1);
      glauber (2,2,1); usoft (2,2,2); the hybrids (1,2,1), (2,1,1), (1,2,3/2), (2,1,3/2) of
      Diehl et al., Sec. 2.2 (exponents of lambda for the plus, minus and transverse components).

The plus and the minus component of L can each be routed through the box in two ways; this is the
shift K -> K + c+ L+ p1 + c- L- p2 with c+, c- in {-1, 0, 1}, and all nine are tried.

For each region the integrand (numerator over denominators) is evaluated with integer arithmetic at
lambda = t^2 for two values of t; its power of t is the logarithm of the ratio, which is an integer
up to corrections of relative order t. With the measure this gives the pointwise power P of
lambda: P = 0 is the power of the one-loop DPS term, P > 0 is suppressed. P is the power of the
integrand in the region, for generic values of the O(1) coefficients. It is not the power of the
integral: an integral without scale vanishes, a contribution analytic in p_T is not part of the
DPS term, and cancellations between graphs (Ward identities) are not seen.

Each region is also assigned its limit lambda -> 0: every line is then hard, collinear to p1 or p2,
or has zero momentum, and the LPs of reduced.py decide whether this configuration is a pinch
surface.
"""
import itertools
import json
import math
import random
import sys
from collections import defaultdict
from fractions import Fraction as F

import numpy as np

import reduced as R
from graphs import Graph, all_graphs

ETA = (1, -1, -1, -1)
X0, Y0 = F(3, 7), F(2, 5)


# ---------------------------------------------------------------------------------------------
# vectors and vertex tensors (integers)
# ---------------------------------------------------------------------------------------------
def sud(a, c, px, py):
    """a p1 + c p2 + perp, in Cartesian components (E, x, y, z)"""
    return (a + c, px, py, a - c)


def dot(u, v):
    return u[0] * v[0] - u[1] * v[1] - u[2] * v[2] - u[3] * v[3]


def add(*vs):
    return tuple(sum(c) for c in zip(*vs))


def scale(s, v):
    return tuple(s * c for c in v)


def V3(p, q, r):
    T = np.zeros((4, 4, 4), dtype=object)
    d1, d2, d3 = add(p, scale(-1, q)), add(q, scale(-1, r)), add(r, scale(-1, p))
    for m in range(4):
        for n in range(4):
            if m == n:
                for o in range(4):
                    T[m][n][o] += ETA[m] * d1[o]
                    T[o][m][n] += ETA[m] * d2[o]
                    T[n][o][m] += ETA[m] * d3[o]
    return T


def H2(k1, k2):
    T = np.zeros((4, 4), dtype=object)
    kk = dot(k1, k2)
    for m in range(4):
        T[m][m] += kk * ETA[m]
        for n in range(4):
            T[m][n] -= k2[m] * k1[n]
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


EPS = _eps()                                             # epsilon^{0123} = +1, upper indices


def A2(k1, k2):
    """vertex A g g of A G^a_{mu nu} Gdual^{a mu nu}: epsilon^{mu nu rho sigma} k1_rho k2_sigma"""
    l1 = [ETA[i] * k1[i] for i in range(4)]
    l2 = [ETA[i] * k2[i] for i in range(4)]
    T = np.zeros((4, 4), dtype=object)
    for m in range(4):
        for n in range(4):
            T[m][n] = sum(EPS[m][n][r][s] * l1[r] * l2[s] for r in range(4) for s in range(4) if EPS[m][n][r][s])
    return T


def A3(q):
    """vertex A g g g: epsilon^{mu nu rho sigma} q_sigma, q the momentum of the pseudoscalar
    (G Gdual is the divergence of the Chern-Simons current; there is no vertex A g g g g)"""
    lq = [ETA[i] * q[i] for i in range(4)]
    T = np.zeros((4, 4, 4), dtype=object)
    for m in range(4):
        for n in range(4):
            for o in range(4):
                T[m][n][o] = sum(EPS[m][n][o][s] * lq[s] for s in range(4) if EPS[m][n][o][s])
    return T


def _v4():
    out = []
    for which in range(3):
        T = np.zeros((4, 4, 4, 4), dtype=object)
        for m in range(4):
            for n in range(4):
                a, b = ETA[m], ETA[n]
                if which == 0:      # g^{m r} g^{n s} - g^{m s} g^{n r}
                    T[m][n][m][n] += a * b
                    T[m][n][n][m] -= a * b
                elif which == 1:    # g^{m n} g^{r s} - g^{m s} g^{n r}
                    T[m][m][n][n] += a * b
                    T[m][n][n][m] -= a * b
                else:               # g^{m n} g^{r s} - g^{m r} g^{n s}
                    T[m][m][n][n] += a * b
                    T[m][n][m][n] -= a * b
        out.append(T)
    return out


V4 = _v4()
ETA_ARR = np.array(ETA, dtype=object)


def contract(tensors, lower=True):
    """tensors: list of (array, labels); a shared label is summed over, with the metric if lower"""
    tensors = list(tensors)
    while len(tensors) > 1:
        done = False
        for i in range(len(tensors)):
            for j in range(i + 1, len(tensors)):
                A, la = tensors[i]
                B, lb = tensors[j]
                shared = [l for l in la if l in lb]
                if not shared:
                    continue
                for l in (shared if lower else []):      # lower the index on A
                    ax = la.index(l)
                    shape = [1] * A.ndim
                    shape[ax] = 4
                    A = A * ETA_ARR.reshape(shape)
                C = np.tensordot(A, B, axes=([la.index(l) for l in shared], [lb.index(l) for l in shared]))
                labels = [l for l in la if l not in shared] + [l for l in lb if l not in shared]
                tensors = [t for k, t in enumerate(tensors) if k not in (i, j)] + [(C, labels)]
                done = True
                break
            if done:
                break
        if not done:                                         # no common index left: outer product
            (A, la), (B, lb) = tensors[0], tensors[1]
            tensors = tensors[2:] + [(np.multiply.outer(A, B), la + lb)]
    return tensors[0]


def axial(q, n):
    """(q.n)^2 times the axial-gauge propagator numerator, both indices lowered:
    -g (q.n)^2 + (q n + n q)(q.n) - n^2 q q;  q_mu D^{mu nu} = q^2 [...],  n_mu D^{mu nu} = 0"""
    qn, nn = dot(q, n), dot(n, n)
    T = np.zeros((4, 4), dtype=object)
    for m in range(4):
        for k in range(4):
            v = (q[m] * n[k] + n[m] * q[k]) * qn - nn * q[m] * q[k]
            if m == k:
                v -= ETA[m] * qn * qn
            T[m][k] = ETA[m] * ETA[k] * v
    return T


def slots_of(graph, v, mom, ext, gauge):
    """(index label, momentum into the vertex) for every gluon at the vertex v"""
    slots = []
    for name, t, h, _ in graph.edges:
        if h == v:
            slots.append((name + ('#h' if gauge else ''), mom[name]))
        if t == v:
            slots.append((name + ('#t' if gauge else ''), scale(-1, mom[name])))
    if v in graph.gluon_leg:
        slots.append(('ext_' + graph.gluon_leg[v], ext[graph.gluon_leg[v]]))
    return slots


def numerators(graph, mom, ext, gauge=None, model='H', override=None):
    """N^{alpha beta} (indices of the incoming gluons p1, p2) for every choice of four-gluon structure.
    gauge None: Feynman gauge (metric). gauge = n: axial gauge n.A = 0; the result is then multiplied
    by the product of (q_e.n)^2 over the internal gluon lines.
    model 'H': effective vertices of H G G; 'A': of A G Gdual.
    override = (tensors, lines): the vertices in the dictionary 'tensors' get the given tensor
    (None: no tensor) and the lines in 'lines' carry no gluon propagator; used for a closed ghost or
    quark loop (power_loops.py)."""
    special, skip = override if override else ({}, set())
    g4 = [v for v in graph.vertices if graph.vtype[v] == 'g4']
    out = []
    for choice in itertools.product(range(3), repeat=len(g4)):
        pick = dict(zip(g4, choice))
        tensors = []
        for v in graph.vertices:
            if v in special:
                if special[v] is not None:
                    tensors.append(special[v])
                continue
            slots = slots_of(graph, v, mom, ext, gauge)
            typ = graph.vtype[v]
            if typ == 'g3' or (typ == 'H3' and model == 'H'):
                T = V3(*[m for _, m in slots])
            elif typ == 'H3':
                T = A3(add(*[m for _, m in slots]))
            elif typ == 'g4':
                T = V4[pick[v]]
            elif typ == 'H2':
                T = (H2 if model == 'H' else A2)(slots[0][1], slots[1][1])
            else:
                raise ValueError(typ)
            tensors.append((T, [l for l, _ in slots]))
        if gauge:
            for name, t, h, _ in graph.edges:
                if name not in skip:
                    tensors.append((axial(mom[name], gauge), [name + '#t', name + '#h']))
        T, labels = contract(tensors, lower=not gauge)
        if labels == ['ext_p2', 'ext_p1']:
            T = T.T
        elif labels != ['ext_p1', 'ext_p2']:
            raise ArithmeticError(labels)
        out.append(T)
    return out


def degree(graph):
    return sum({'g3': 1, 'H3': 1, 'g4': 0, 'H2': 2}[t] for t in graph.vtype.values())


# ---------------------------------------------------------------------------------------------
# regions
# ---------------------------------------------------------------------------------------------
K_MODES = {'dps': 6, 'dps_hc': 3, 'c1': 4, 'c2': 4, 'hard': 0, 'soft': 4}        # measure, powers of lambda
L_MODES = {'hard': 0, 'c1+': 4, 'c1-': 4, 'c2+': 4, 'c2-': 4, 'hc1+': 2, 'hc1-': 2, 'hc2+': 2, 'hc2-': 2,
           'soft': 4, 'glauber': 6, 'usoft': 8, 'h(1,2,1)': 5, 'h(2,1,1)': 5,
           'h(1,2,3/2)': 6, 'h(2,1,3/2)': 6}
K_PERP = {'dps': 2, 'dps_hc': 1, 'c1': 2, 'c2': 2, 'hard': 0, 'soft': 2}          # power of t of the transverse momentum
L_PERP = {'hard': 0, 'c1+': 2, 'c1-': 2, 'c2+': 2, 'c2-': 2, 'hc1+': 1, 'hc1-': 1, 'hc2+': 1, 'hc2-': 1,
          'soft': 2, 'glauber': 2, 'usoft': 4, 'h(1,2,1)': 2, 'h(2,1,1)': 2, 'h(1,2,3/2)': 3, 'h(2,1,3/2)': 3}


def routings(kmode, lmode):
    """the shifts K -> K + c+ L+ p1 + c- L- p2 + c_perp L_perp; the transverse one only matters
    when the transverse momentum of L is parametrically larger than that of K"""
    perp = (-1, 0, 1) if L_PERP[lmode] < K_PERP[kmode] else (0,)
    return [(cp, cm, ct) for cp in (-1, 0, 1) for cm in (-1, 0, 1) for ct in perp]


SOFT_TYPE = {'soft': (2, 2, 2), 'glauber': (4, 4, 2), 'usoft': (4, 4, 4), 'h(1,2,1)': (2, 4, 2), 'h(2,1,1)': (4, 2, 2),
             'h(1,2,3/2)': (2, 4, 3), 'h(2,1,3/2)': (4, 2, 3)}                   # powers of t = lambda^(1/2)


def coefficients(rng):
    def r():                                             # generic: large numerators and denominators,
        return F(rng.choice([-1, 1]) * rng.randint(20011, 99991), rng.randint(30011, 79999))   # values in (0.25, 3.4)
    return {name: r() for name in ('a', 'c', 'k1', 'k2', 'la', 'lc', 'l1', 'l2', 'q1', 'q2',
                                   'alpha', 'beta', 'h1', 'h2', 'h3', 'h4', 'g1', 'g2', 'g3', 'g4')}


def momenta(kmode, lmode, cplus, cminus, co, t, x=X0, y=Y0, cperp=0):
    """Sudakov components (plus, minus, px, py) of K, L and q as Fractions; t = lambda^(1/2)"""
    lam = t * t
    z = F(2, 11)                                     # generic: no accidental relation with x, y
    if lmode == 'hard':
        L = (co['h1'], co['h2'], co['h3'], co['h4'])
    elif lmode in ('c1+', 'c1-'):
        L = ((z if lmode[-1] == '+' else -z), lam ** 2 * co['lc'], lam * co['l1'], lam * co['l2'])
    elif lmode in ('c2+', 'c2-'):
        L = (lam ** 2 * co['la'], (z if lmode[-1] == '+' else -z), lam * co['l1'], lam * co['l2'])
    elif lmode in ('hc1+', 'hc1-'):
        L = ((z if lmode[-1] == '+' else -z), lam * co['lc'], t * co['l1'], t * co['l2'])
    elif lmode in ('hc2+', 'hc2-'):
        L = (lam * co['la'], (z if lmode[-1] == '+' else -z), t * co['l1'], t * co['l2'])
    else:
        n = SOFT_TYPE[lmode]
        L = (t ** n[0] * co['la'], t ** n[1] * co['lc'], t ** n[2] * co['l1'], t ** n[2] * co['l2'])
    if kmode == 'dps':
        K = (x + lam ** 2 * co['a'], lam ** 2 * co['c'], lam * co['k1'], lam * co['k2'])
    elif kmode == 'dps_hc':
        K = (x + lam * co['a'], lam * co['c'], t * co['k1'], t * co['k2'])
    elif kmode == 'c1':
        K = (abs(co['alpha']) / 3, lam ** 2 * co['c'], lam * co['k1'], lam * co['k2'])
    elif kmode == 'c2':
        K = (lam ** 2 * co['a'], abs(co['beta']) / 3, lam * co['k1'], lam * co['k2'])
    elif kmode == 'hard':
        K = (co['g1'], co['g2'], co['g3'], co['g4'])
    elif kmode == 'soft':
        K = (lam * co['a'], lam * co['c'], lam * co['k1'], lam * co['k2'])
    else:
        raise ValueError(kmode)
    K = (K[0] + cplus * L[0], K[1] + cminus * L[1], K[2] + cperp * L[2], K[3] + cperp * L[3])
    q = (lam * co['q1'], lam * co['q2'])
    return K, L, q


def mode_selfcheck():
    """the tables K_MODES, L_MODES (measure) and K_PERP, L_PERP against the momenta themselves: the
    power of every component is read off from two values of t and the measure is
    (plus) + (minus) + 2 (transverse) in four dimensions. Raises if a table entry is wrong."""
    co = coefficients(random.Random(11))
    lt1, lt2 = -math.log(T1), -math.log(T2)

    def powers(vec1, vec2):
        out = []
        for a, b in ((vec1[0], vec2[0]), (vec1[1], vec2[1]), (vec1[2], vec2[2])):
            out.append(0 if a == b else valuation(logabs(a), logabs(b), lt1, lt2))
        return out                                           # powers of t of plus, minus, transverse

    for kmode in K_MODES:
        vs = []
        for T in (T1, T2):
            K, _, _ = momenta(kmode, 'soft', 0, 0, co, F(1, T))
            base = X0 if kmode in ('dps', 'dps_hc') else 0
            vs.append((K[0] - base, K[1], K[2]))
        p = powers(*vs)
        if F(p[0] + p[1] + 2 * p[2], 2) != K_MODES[kmode] or p[2] != K_PERP[kmode]:
            raise ArithmeticError(f'table entry of the scaling {kmode} of K does not match its momenta')
    for lmode in L_MODES:
        vs = []
        for T in (T1, T2):
            _, L, _ = momenta('dps', lmode, 0, 0, co, F(1, T))
            vs.append((L[0], L[1], L[2]))
        p = powers(*vs)
        if F(p[0] + p[1] + 2 * p[2], 2) != L_MODES[lmode] or p[2] != L_PERP[lmode]:
            raise ArithmeticError(f'table entry of the scaling {lmode} of L does not match its momenta')
    return True


def integer_momenta(graph, K, L, q, x=X0, y=Y0):
    """Cartesian integer vectors of all lines and of p1, p2, and the common denominator"""
    base = {'K': sud(*K), 'L': sud(*L), 'p1': sud(F(1), F(0), F(0), F(0)), 'p2': sud(F(0), F(1), F(0), F(0)),
            'Q1': sud(x, y, q[0], q[1])}
    D = 1
    for v in base.values():
        for c in v:
            D = D * c.denominator // math.gcd(D, c.denominator)
    ints = {s: tuple(int(c * D) for c in v) for s, v in base.items()}
    mom = {}
    for name, t, h, _ in graph.edges:
        mom[name] = add(*[scale(c, ints[s]) for s, c in graph.mom[name].items()])
    return mom, ints, D


class Accidental(ArithmeticError):
    pass


def logabs(n):
    return math.log(abs(n)) if n else None


def valuation(v1, v2, lt1, lt2):
    """power of t of a quantity with values v1, v2 (logarithms of absolute values) at t1, t2"""
    if v1 is None or v2 is None:
        return None
    p = (v1 - v2) / (lt1 - lt2)
    if abs(p - round(p)) > 0.02:
        raise Accidental(f'non-integer power {p}')       # a coefficient that is accidentally small
    return round(p)


T1, T2 = 10 ** 6, 10 ** 8


AXIAL_N = (2, 0, 0, 0)                 # n = p1 + p2: temporal gauge
AXIAL_M = (5, 0, 0, 1)                 # n = 3 p1 + 2 p2: a second time-like gauge vector


def region(graph, kmode, lmode, cplus, cminus, co, want_numerator=True, x=X0, y=Y0, gauge=None, force=False, cperp=0,
           num=None, gluons=None):
    """pointwise power of one region; {'accidental': ...} if a coefficient of this draw is accidentally
    small, so that the two evaluations do not give an integer power (the other draw then decides).
    num: the numerator function (default: numerators); gluons: the lines that carry a gluon
    propagator (default: all)"""
    try:
        return _region(graph, kmode, lmode, cplus, cminus, co, want_numerator, x, y, gauge, force, cperp, num, gluons)
    except Accidental as err:
        return {'accidental': str(err)}


def _region(graph, kmode, lmode, cplus, cminus, co, want_numerator=True, x=X0, y=Y0, gauge=None, force=False, cperp=0,
            num=None, gluons=None):
    num = num or numerators
    gluons = [e[0] for e in graph.edges] if gluons is None else gluons
    data = []
    for T in (T1, T2):
        K, L, q = momenta(kmode, lmode, cplus, cminus, co, F(1, T), x, y, cperp)
        mom, ints, D = integer_momenta(graph, K, L, q, x, y)
        data.append((mom, ints, D))
    lt1, lt2 = -math.log(T1), -math.log(T2)
    dens = {}
    for name, _, _, _ in graph.edges:
        v = []
        for mom, ints, D in data:
            sq = dot(mom[name], mom[name])
            v.append(None if sq == 0 else math.log(abs(sq)) - 2 * math.log(D))
        if v[0] is None or v[1] is None:
            return {'exactly on shell': name}
        dens[name] = valuation(v[0], v[1], lt1, lt2)
    measure = K_MODES[kmode] + L_MODES[lmode]
    lower = measure - F(sum(dens.values()), 2)
    out = {'denominators': dens, 'measure': measure, 'lower bound': lower}
    if gauge:
        # every entry of the gauge propagator numerator d(q) is bounded by t^(prop[e]); vertices are O(1)
        gain = 0
        for name in gluons:
            vals = []
            for i, (mom, ints, D) in enumerate(data):
                qn = dot(mom[name], gauge)
                if qn == 0:
                    return {'singular gauge denominator': name}
                Dt = axial(mom[name], gauge)
                vals.append([None if e == 0 else math.log(abs(e)) - 2 * math.log(abs(qn)) for e in Dt.flatten()])
            worst = min(valuation(a, b, lt1, lt2) for a, b in zip(*vals) if a is not None and b is not None)
            gain += min(worst, 0)
        out['gauge enhancement'] = gain
        lower = lower + F(gain, 2)
        out['lower bound'] = lower
    if want_numerator and (force or lower <= 0):
        d = degree(graph)
        tensors = [num(graph, mom, ints, gauge) for mom, ints, D in data]
        extra = [0.0, 0.0]                               # logarithm of the product of (q.n)^2
        if gauge:
            for i, (mom, ints, D) in enumerate(data):
                for name in gluons:
                    extra[i] += 2 * math.log(abs(dot(mom[name], gauge)))
        best = {0: None, 2: None}
        for s in range(len(tensors[0])):
            A, B = tensors[0][s], tensors[1][s]
            combos = {0: [(A[1][1] + A[2][2], B[1][1] + B[2][2]), (A[1][2] - A[2][1], B[1][2] - B[2][1])],
                      2: [(A[1][1] - A[2][2], B[1][1] - B[2][2]), (A[1][2] + A[2][1], B[1][2] + B[2][1])]}
            for nu, pairs in combos.items():
                for a, b in pairs:
                    la, lb = logabs(a), logabs(b)
                    if la is None or lb is None:
                        continue
                    val = valuation(la - d * math.log(data[0][2]) - extra[0],
                                    lb - d * math.log(data[1][2]) - extra[1], lt1, lt2)
                    if best[nu] is None or val < best[nu]:
                        best[nu] = val
        out['numerator'] = best
        base = measure - F(sum(dens.values()), 2)
        out['P'] = {nu: (None if best[nu] is None else base + F(best[nu], 2)) for nu in best}
    return out


# ---------------------------------------------------------------------------------------------
# the limit lambda -> 0 of a region and its pinch test
# ---------------------------------------------------------------------------------------------
_surface_cache = {}


def surface(graph, kmode, lmode, cplus, cminus, co, x=X0, y=Y0, cperp=0):
    """classify every line at lambda = 0 and decide the configuration with the LPs of reduced.py"""
    K, L, q = momenta(kmode, lmode, cplus, cminus, co, F(0), x, y, cperp)
    base = {'K': K, 'L': L, 'p1': (F(1), F(0), F(0), F(0)), 'p2': (F(0), F(1), F(0), F(0)), 'Q1': (x, y, q[0], q[1])}
    label = {}
    for name, t, h, _ in graph.edges:
        v = [sum(c * base[s][i] for s, c in graph.mom[name].items()) for i in range(4)]
        if all(c == 0 for c in v):
            label[name] = 'S'
        elif v[1] == 0 and v[2] == 0 and v[3] == 0:
            label[name] = '1+' if v[0] > 0 else '1-'
        elif v[0] == 0 and v[2] == 0 and v[3] == 0:
            label[name] = '2+' if v[1] > 0 else '2-'
        else:
            label[name] = 'H'
    return label, classify(graph, label, x, y)


def classify(graph, label, x=X0, y=Y0):
    """a labelling of the lines (H hard, i.e. contracted; 1+, 1-, 2+, 2- collinear to p1 or p2, along
    or against the stored direction; S zero momentum): reduced diagram, pinch test by the linear
    programmes and by the predicate of the general argument, hard subgraphs"""
    key = (graph.name, tuple(sorted(label.items())), x, y)
    if key in _surface_cache:
        return _surface_cache[key]
    # contract the hard lines, delete the soft ones
    parent = {v: v for v in graph.vertices}

    def find(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v
    for name, t, h, _ in graph.edges:
        if label[name] == 'H':
            parent[find(t)] = find(h)
    classes = sorted({find(v) for v in graph.vertices})
    index = {c: i for i, c in enumerate(classes)}
    legs = {'p1': None, 'p2': None, 'S1': index[find('H1')], 'S2': index[find('H2')]}
    for v, sym in graph.gluon_leg.items():
        legs[sym] = index[find(v)]
    arcs1, arcs2 = [], []
    for name, t, h, _ in graph.edges:
        lab = label[name]
        if lab in ('S', 'H'):
            continue
        arc = (index[find(t)], index[find(h)]) if lab[1] == '+' else (index[find(h)], index[find(t)])
        (arcs1 if lab[0] == '1' else arcs2).append(arc)
    diagram = {'V': len(classes), 'legs': legs, 'edges': arcs1 + arcs2}
    stats = R.Stats()
    dp, dm = R.demands(diagram, x, y)
    ok1, z1 = R.decide_flow(len(classes), arcs1, dp, stats)
    ok2, z2 = R.decide_flow(len(classes), arcs2, dm, stats)
    pinch = False
    if ok1 and ok2:
        pinch, pos = R.decide_cn(len(classes), arcs1, arcs2, stats)
        if pinch:
            R.check_point(diagram, arcs1 + arcs2, [1] * len(arcs1) + [2] * len(arcs2), list(z1) + list(z2), pos, x, y)
    kind = R.general_argument(diagram, arcs1, arcs2)
    if pinch != (kind is not None):
        raise ArithmeticError('LP and general argument disagree on a surface of a graph')
    blobs = []
    hard_edges = [e for e in graph.edges if label[e[0]] == 'H']
    for c in sorted({find(e[1]) for e in hard_edges}):
        members = {v for v in graph.vertices if find(v) == c}
        inside = [e for e in hard_edges if e[1] in members]
        enter = set()
        for name, t, h, _ in graph.edges:
            if label[name] != 'H' and (t in members or h in members):
                enter.add(label[name][0])
        tags = []
        for v in members:
            for sym, _ in graph.ext[v]:
                tags.append({'p1': 'p1', 'p2': 'p2', 'Q1': 'S1', 'Q2': 'S2'}[sym])
                enter.add({'p1': '1', 'p2': '2', 'Q1': 'Q', 'Q2': 'Q'}[sym])
        if 'Q' in enter or ('1' in enter and '2' in enter):
            scale = 'hard scale'
        elif '1' in enter:
            scale = 'only momenta collinear to p1'
        elif '2' in enter:
            scale = 'only momenta collinear to p2'
        else:
            scale = 'no momentum'
        blobs.append({'legs': sorted(tags), 'scale': scale, 'loops': len(inside) - len(members) + 1})
    result = {'pinch': pinch, 'kind': kind, 'lines': dict(label), 'signature': signature(diagram, arcs1, arcs2),
              'blobs': blobs,
              'soft': sorted(n for n, l in label.items() if l == 'S'), 'hard': sorted(n for n, l in label.items() if l == 'H')}
    _surface_cache[key] = result
    return result


def signature(diagram, arcs1, arcs2):
    """reduced diagram up to the names of the vertices without legs, two-line vertices removed"""
    legs = diagram['legs']
    arcs = [(t, h, 1) for t, h in arcs1] + [(t, h, 2) for t, h in arcs2]
    legv = set(legs.values())
    changed = True
    while changed:                                           # remove a vertex with one line in, one out, same type
        changed = False
        for v in range(diagram['V']):
            if v in legv:
                continue
            inc = [a for a in arcs if a[1] == v]
            out = [a for a in arcs if a[0] == v]
            if len(inc) == 1 and len(out) == 1 and inc[0][2] == out[0][2] and inc[0] != out[0]:
                arcs.remove(inc[0])
                arcs.remove(out[0])
                arcs.append((inc[0][0], out[0][1], inc[0][2]))
                changed = True
                break
    used = sorted({v for a in arcs for v in a[:2]} | legv)
    free = [v for v in used if v not in legv]

    def name(v, m):
        tags = sorted((l for l, w in legs.items() if w == v), key=R.LEGS.index)
        return '{' + ','.join(tags) + '}' if tags else f'v{m[v]}'
    best = None
    for perm in itertools.permutations(range(len(free))):
        m = dict(zip(free, perm))
        parts = []
        for typ in (1, 2):
            parts.append(' '.join(sorted(f'{name(t, m)}>{name(h, m)}' for t, h, ty in arcs if ty == typ)) or '-')
        s = ' | '.join(parts)
        if best is None or s < best:
            best = s
    return best


def integrand(graph, kmode, lmode, cplus, cminus, co, T, gauge=None, x=X0, y=Y0, cperp=0, num=None, gluons=None):
    """exact values at t = 1/T: the denominators q_e^2 and, for nu = 0 and 2, the two helicity
    combinations of the numerator (divided by the gauge denominators)"""
    K, L, q = momenta(kmode, lmode, cplus, cminus, co, F(1, T), x, y, cperp)
    mom, ints, D = integer_momenta(graph, K, L, q, x, y)
    dens = {name: F(dot(mom[name], mom[name]), D * D) for name, _, _, _ in graph.edges}
    norm = D ** degree(graph)
    if gauge:
        for name in ([e[0] for e in graph.edges] if gluons is None else gluons):
            norm *= dot(mom[name], gauge) ** 2
    nums = {0: [], 2: []}
    for A in (num or numerators)(graph, mom, ints, gauge):
        nums[0] += [F(A[1][1] + A[2][2], norm), F(A[1][2] - A[2][1], norm)]
        nums[2] += [F(A[1][1] - A[2][2], norm), F(A[1][2] + A[2][1], norm)]
    return dens, nums


def _near_one(r):
    return abs(r - 1) < F(1, 1000)


def flags(graph, kmode, lmode, cplus, cminus, co, gauge=None, x=X0, y=Y0, cperp=0, numer=None):
    """two properties of the leading term of the integrand in a region, tested at t = 1/T2:
    'pT blind'   the integrand does not change when q_perp is changed (ratio -> 1);
    'separable'  no denominator depends on both the coefficients of L and those of K and q, i.e.
                 D(L,K) D(L',K') = D(L,K') D(L',K) for every line."""
    rq = random.Random(77)
    alt = coefficients(rq)
    coq = dict(co, q1=alt['q1'], q2=alt['q2'])
    coL = dict(co, **{k: alt[k] for k in ('la', 'lc', 'l1', 'l2', 'h1', 'h2', 'h3', 'h4')})
    coK = dict(co, **{k: alt[k] for k in ('a', 'c', 'k1', 'k2', 'q1', 'q2', 'alpha', 'beta', 'g1', 'g2', 'g3', 'g4')})
    coLK = dict(coL, **{k: alt[k] for k in ('a', 'c', 'k1', 'k2', 'q1', 'q2', 'alpha', 'beta', 'g1', 'g2', 'g3', 'g4')})
    numer = numer or integrand
    d0, n0 = numer(graph, kmode, lmode, cplus, cminus, co, T2, gauge, x, y, cperp)
    dq, nq = numer(graph, kmode, lmode, cplus, cminus, coq, T2, gauge, x, y, cperp)
    blind = all(_near_one(d0[e] / dq[e]) for e in d0)
    for nu in n0:                                        # relative to the largest helicity combination
        size = max([abs(v) for v in n0[nu] + nq[nu]] or [F(0)])
        if size and any(abs(a - b) > size / 1000 for a, b in zip(n0[nu], nq[nu])):
            blind = False
    out = {'pT blind': blind}
    K_, L_, q_ = momenta(kmode, lmode, cplus, cminus, coL, F(1, T2), x, y, cperp)
    dL = {n: F(dot(m, m), D * D) for (mom, ints, D) in [integer_momenta(graph, K_, L_, q_, x, y)] for n, m in mom.items()}
    K_, L_, q_ = momenta(kmode, lmode, cplus, cminus, coK, F(1, T2), x, y, cperp)
    dK = {n: F(dot(m, m), D * D) for (mom, ints, D) in [integer_momenta(graph, K_, L_, q_, x, y)] for n, m in mom.items()}
    K_, L_, q_ = momenta(kmode, lmode, cplus, cminus, coLK, F(1, T2), x, y, cperp)
    dLK = {n: F(dot(m, m), D * D) for (mom, ints, D) in [integer_momenta(graph, K_, L_, q_, x, y)] for n, m in mom.items()}
    mixed = [e for e in d0 if not _near_one(d0[e] * dLK[e] / (dL[e] * dK[e]))]
    out['separable'] = (not mixed) or separable(graph, kmode, lmode, cplus, cminus, co, x, y, cperp)
    out['lines that depend on both loops'] = mixed
    return out


def separable(graph, kmode, lmode, cplus, cminus, co, x=X0, y=Y0, cperp=0):
    """True if, after a shift of the transverse momentum of K by that of L where this does not change
    the scaling of K, no denominator depends on both the coefficients of L and those of K and q"""
    alt = coefficients(random.Random(77))
    kk = ('a', 'c', 'k1', 'k2', 'q1', 'q2', 'alpha', 'beta', 'g1', 'g2', 'g3', 'g4')
    ll = ('la', 'lc', 'l1', 'l2', 'h1', 'h2', 'h3', 'h4')
    sets = [co, dict(co, **{k: alt[k] for k in ll}), dict(co, **{k: alt[k] for k in kk}),
            dict(co, **{k: alt[k] for k in ll + kk})]
    shifts = [cperp] + ([c for c in (-1, 0, 1) if c != cperp] if L_PERP[lmode] >= K_PERP[kmode] else [])
    for ct in shifts:
        d = []
        for cs in sets:
            K_, L_, q_ = momenta(kmode, lmode, cplus, cminus, cs, F(1, T2), x, y, ct)
            mom, ints, D = integer_momenta(graph, K_, L_, q_, x, y)
            d.append({n: F(dot(m, m), D * D) for n, m in mom.items()})
        if all(_near_one(d[0][e] * d[3][e] / (d[1][e] * d[2][e])) for e in d[0]):
            return True
    return False


def one_loop_check(model='H'):
    """the box itself: P = 0 in both helicity components at the DPS scaling"""
    vertex = H2 if model == 'H' else A2
    rng = random.Random(5)
    co = coefficients(rng)
    vals = []
    for T in (T1, T2):
        t = F(1, T)
        lam = t * t
        K = (X0 + lam ** 2 * co['a'], lam ** 2 * co['c'], lam * co['k1'], lam * co['k2'])
        q = (lam * co['q1'], lam * co['q2'])
        base = {'K': sud(*K), 'p1': sud(F(1), F(0), F(0), F(0)), 'p2': sud(F(0), F(1), F(0), F(0)), 'Q1': sud(X0, Y0, *q)}
        D = 1
        for v in base.values():
            for c in v:
                D = D * c.denominator // math.gcd(D, c.denominator)
        i = {s: tuple(int(c * D) for c in v) for s, v in base.items()}
        k, kb = i['K'], add(i['p1'], scale(-1, i['K']))
        r, rb = add(i['Q1'], scale(-1, i['K'])), add(i['p2'], scale(-1, i['Q1']), i['K'])
        tensors = [(V3(i['p1'], scale(-1, k), scale(-1, kb)), ['ext_p1', 'k', 'kb']),
                   (V3(i['p2'], scale(-1, r), scale(-1, rb)), ['ext_p2', 'r', 'rb']),
                   (vertex(k, r), ['k', 'r']), (vertex(kb, rb), ['kb', 'rb'])]
        N, labels = contract(tensors)
        if labels != ['ext_p1', 'ext_p2']:
            N = N.T
        den = sum(math.log(abs(dot(v, v))) - 2 * math.log(D) for v in (k, kb, r, rb))
        vals.append((N, D, den))
    lt1, lt2 = -math.log(T1), -math.log(T2)
    out = {}
    (A, D1, d1), (B, D2, d2) = vals
    dv = valuation(d1, d2, lt1, lt2)
    for nu, pairs in {0: [(A[1][1] + A[2][2], B[1][1] + B[2][2]), (A[1][2] - A[2][1], B[1][2] - B[2][1])],
                      2: [(A[1][1] - A[2][2], B[1][1] - B[2][2]), (A[1][2] + A[2][1], B[1][2] + B[2][1])]}.items():
        best = None
        for a, b in pairs:
            if a == 0 or b == 0:
                continue
            v = valuation(logabs(a) - 6 * math.log(D1), logabs(b) - 6 * math.log(D2), lt1, lt2)
            best = v if best is None or v < best else best
        out[nu] = 6 + F(best - dv, 2)
    return out


if __name__ == '__main__':
    import time
    print('tables of the scalings against the momenta:', mode_selfcheck())
    print('one-loop box, P for nu = 0 and |nu| = 2: H', one_loop_check('H'), ' A', one_loop_check('A'))
    g = Graph('k', 'rb')
    co = coefficients(random.Random(1))
    t0 = time.time()
    for lmode in ('soft', 'glauber', 'usoft', 'h(1,2,1)', 'hard', 'c1+'):
        best = None
        for cp in (-1, 0, 1):
            for cm in (-1, 0, 1):
                out = region(g, 'dps', lmode, cp, cm, co)
                if 'P' in out:
                    lab, surf = surface(g, 'dps', lmode, cp, cm, co)
                    print(f'  {lmode:10s} c=({cp:+d},{cm:+d}) lower {str(out["lower bound"]):>5s} P {out["P"]} pinch {surf["pinch"]} {surf["kind"]}')
    print('seconds', round(time.time() - t0, 2))
