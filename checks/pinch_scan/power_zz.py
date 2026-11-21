#!/usr/bin/env python3
"""Pointwise leading power for g g -> Z Z through one massless quark loop (note, Sec. 5).

Graphs: the quark box with the vertices in the order p1, Z1, p2, Z2 around the loop (the crossed
box of the Letter, Fig. 1(b)), plus one gluon between two sites; a site is one of the four quark
lines or one of the two incoming gluons (three-gluon vertex). These are the two-loop graphs of the
class with both Z bosons on one quark loop that contain the box: 19 graphs.

The quark loop is a trace of slashed vectors. With massless quarks it splits into the two
chiralities, T_L and T_R (products of the 2x2 matrices p.sigma and p.sigma-bar); with the coupling
gamma^mu (v + a gamma_5) at both Z vertices the trace is (v-a)^2 T_L + (v+a)^2 T_R, so that
T_L + T_R multiplies v^2 + a^2 and T_R - T_L multiplies 2 v a. Both are reported.

Polarisations: transverse x and y for the gluons, a fixed generic combination of the three
polarisation vectors for each Z. Everything else (regions, routing, gauges, valuation, the limit
lambda -> 0 and its pinch test) is that of power.py.
"""
import itertools
import json
import math
import random
import sys
from fractions import Fraction as F

import numpy as np

import power as P
from graphs import Graph, LINES

ZZ_SITES = ['k', 'kb', 'r', 'rb', 'leg1', 'leg2']
RAISE_INDICES = True         # False reproduces the index error of the first version (test_injection.py)
ALONG = {'k': True, 'r': False, 'rb': True, 'kb': False}     # fermion flow a1 -> H1 -> a2 -> H2 -> a1


# 2x2 matrices of Gaussian integers: (a, b, c, d) with entries (re, im)
def gmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def gadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def mmul(A, B):
    return (gadd(gmul(A[0], B[0]), gmul(A[1], B[2])), gadd(gmul(A[0], B[1]), gmul(A[1], B[3])),
            gadd(gmul(A[2], B[0]), gmul(A[3], B[2])), gadd(gmul(A[2], B[1]), gmul(A[3], B[3])))


def sig(p):          # p_mu sigma^mu = p0 - p.sigma
    return ((p[0] - p[3], 0), (-p[1], p[2]), (-p[1], -p[2]), (p[0] + p[3], 0))


def sigbar(p):       # p_mu sigma-bar^mu = p0 + p.sigma
    return ((p[0] + p[3], 0), (p[1], -p[2]), (p[1], p[2]), (p[0] - p[3], 0))


def traces(vectors):
    """(T_L, T_R) of the closed chain of slashed vectors"""
    out = []
    for first in (sig, sigbar):
        other = sigbar if first is sig else sig
        M = ((1, 0), (0, 0), (0, 0), (1, 0))
        for i, v in enumerate(vectors):
            M = mmul(M, (first if i % 2 == 0 else other)(v))
        out.append(gadd(M[0], M[3]))
    return out


def trace_selftest():
    rng = random.Random(3)
    vs = [tuple(rng.randint(-5, 5) for _ in range(4)) for _ in range(4)]
    TL, TR = traces(vs)
    d = P.dot
    expect = 4 * (d(vs[0], vs[1]) * d(vs[2], vs[3]) - d(vs[0], vs[2]) * d(vs[1], vs[3]) + d(vs[0], vs[3]) * d(vs[1], vs[2]))
    if gadd(TL, TR) != (expect, 0):
        raise ArithmeticError('trace of four gamma matrices')
    two = traces(vs[:2])
    if gadd(*two) != (4 * d(vs[0], vs[1]), 0) or two[0] != two[1]:
        raise ArithmeticError('trace of two gamma matrices')
    # gamma_5 part: T_R - T_L = Tr[gamma_5 a b c d] = -4 i eps(a,b,c,d) up to the sign convention; antisymmetric
    diff = gadd(TR, (-TL[0], -TL[1]))
    sw = traces([vs[1], vs[0], vs[2], vs[3]])
    diff2 = gadd(sw[1], (-sw[0][0], -sw[0][1]))
    if diff[0] != 0 or diff != (-diff2[0], -diff2[1]) or diff == (0, 0):
        raise ArithmeticError('gamma_5 trace')
    return True


UNIT = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]


def loop_sequence(graph):
    """items along the fermion flow: ('v', vertex) and ('p', line, sign)"""
    seq = []
    for vertex, line in (('a1', 'k'), ('H1', 'r'), ('a2', 'rb'), ('H2', 'kb')):
        seq.append(('v', vertex))
        segs = [e for e in graph.edges if e[3] == line]             # stored from tail to head
        if not ALONG[line]:
            segs = segs[::-1]
        for i, e in enumerate(segs):
            seq.append(('p', e[0], 1 if ALONG[line] else -1))
            if i < len(segs) - 1:
                seq.append(('v', e[2] if ALONG[line] else e[1]))
    return seq


def z_polarisations(ints, D, q, x, y):
    """generic combinations of the three polarisation vectors of each Z, as integer vectors with
    their own denominators (the numerator is linear in each)"""
    out = []
    for (fx, fy, sgn, co) in ((x, y, 1, (F(3, 5), F(-4, 7), F(5, 9))), (1 - x, 1 - y, -1, (F(-2, 3), F(7, 11), F(3, 8)))):
        eL = P.sud(fx, -fy, F(0), F(0))
        e1 = P.sud(sgn * q[0] / (2 * fy), F(0), F(1), F(0))
        e2 = P.sud(sgn * q[1] / (2 * fy), F(0), F(0), F(1))
        v = tuple(co[0] * a + co[1] * b + co[2] * c for a, b, c in zip(e1, e2, eL))
        den = 1
        for c in v:
            den = den * c.denominator // math.gcd(den, c.denominator)
        out.append((tuple(int(c * den) for c in v), den))
    return out


def numerators(graph, mom, ints, D, q, gauge=None, x=P.X0, y=P.Y0):
    """for the four gluon polarisation pairs: [T_L + T_R, T_R - T_L] as Gaussian integers, and the
    logarithm of the normalisation that turns them into the true numerator"""
    seq = loop_sequence(graph)
    (eZ1, d1), (eZ2, d2) = z_polarisations(ints, D, q, x, y)
    A, B = graph.sites
    lowered = lambda v: tuple(e * c for e, c in zip(P.ETA, v))

    def prop(name):                                              # gluon propagator, indices lowered
        if gauge:
            return P.axial(mom[name], gauge)
        T = np.zeros((4, 4), dtype=object)
        for m in range(4):
            T[m][m] = P.ETA[m]
        return T

    ends = {graph.edges[-1][1]: 'tail', graph.edges[-1][2]: 'head'}      # the vertices of the new line
    leg_vertex = {leg: [e[1] for e in graph.edges if e[0] == leg + '_in'] for leg in ('leg1', 'leg2')}
    L = mom['ell']
    results = []
    for pol1, pol2 in itertools.product((1, 2), repeat=2):
        eps = {'p1': UNIT[pol1], 'p2': UNIT[pol2]}
        # every gluon vertex on the quark loop gets a fixed vector or an open index
        fixed, open_ = {'H1': eZ1, 'H2': eZ2}, []
        W = None
        three = {}
        for leg, sym, a in (('leg1', 'p1', 'a1'), ('leg2', 'p2', 'a2')):
            if leg_vertex[leg]:
                u = leg_vertex[leg][0]
                lsign = -1 if ends[u] == 'tail' else 1
                V = P.V3(ints[sym], P.scale(-1, mom[leg + '_in']), P.scale(lsign, L))   # indices: ext, leg_in, ell
                M = np.tensordot(np.array(lowered(eps[sym]), dtype=object), V, axes=([0], [0]))   # M^{mu rho}
                M = np.tensordot(prop(leg + '_in'), M, axes=([1], [0]))                       # index at a lowered
                three[leg] = M
                open_.append(a)
            else:
                fixed[a] = eps[sym]
        line_ends = [v for v in ends if v not in ('a1', 'a2') and not any(v in leg_vertex[l] for l in leg_vertex)]
        open_ += sorted(line_ends)
        G = prop('ell')
        if len(three) == 0:                                      # both ends on quark lines
            W = G if ends[open_[0]] == 'tail' else G.T
        elif len(three) == 1:                                    # one end on a leg: M_{mu}^{rho} G_{rho sigma}
            M = list(three.values())[0]
            W = np.tensordot(M, G if ends[open_[1]] == 'head' else G.T, axes=([1], [0]))
        else:                                                    # both on legs
            M1, M2 = three['leg1'], three['leg2']
            u1 = leg_vertex['leg1'][0]
            Gm = G if ends[u1] == 'tail' else G.T
            W = np.tensordot(np.tensordot(M1, Gm, axes=([1], [0])), M2, axes=([1], [1]))
        # W has lower indices; the open vertices below are slashed unit vectors, i.e. gamma matrices
        # with a lower index, so the indices of W are raised first
        if RAISE_INDICES:
            W = np.array([[P.ETA[m] * P.ETA[n] * W[m][n] for n in range(4)] for m in range(4)], dtype=object)
        total = [(0, 0), (0, 0)]
        for mu in range(4):
            for nu in range(4):
                w = W[mu][nu]
                if w == 0:
                    continue
                vec = dict(fixed)
                vec[open_[0]], vec[open_[1]] = UNIT[mu], UNIT[nu]
                chain = [vec[item[1]] if item[0] == 'v' else P.scale(item[2], mom[item[1]]) for item in seq]
                TL, TR = traces(chain)
                total[0] = gadd(total[0], (w * (TL[0] + TR[0]), w * (TL[1] + TR[1])))
                total[1] = gadd(total[1], (w * (TR[0] - TL[0]), w * (TR[1] - TL[1])))
        results.append(total)
    nquark = sum(1 for e in graph.edges if e[3] in LINES)
    lognorm = (nquark + len(three)) * math.log(D) + math.log(d1) + math.log(d2)
    if gauge:
        for name, _, _, parent in graph.edges:
            if parent not in LINES:
                lognorm += 2 * math.log(abs(P.dot(mom[name], gauge)))
    return results, lognorm


def glog(z):
    n = z[0] * z[0] + z[1] * z[1]
    return None if n == 0 else 0.5 * math.log(n)


def region(graph, kmode, lmode, cplus, cminus, co, gauge=None, x=P.X0, y=P.Y0, force=False, cperp=0):
    try:
        return _region(graph, kmode, lmode, cplus, cminus, co, gauge, x, y, force, cperp)
    except P.Accidental as err:
        return {'accidental': str(err)}


def _region(graph, kmode, lmode, cplus, cminus, co, gauge, x, y, force, cperp=0):
    data = []
    for T in (P.T1, P.T2):
        K, L, q = P.momenta(kmode, lmode, cplus, cminus, co, F(1, T), x, y, cperp)
        mom, ints, D = P.integer_momenta(graph, K, L, q, x, y)
        data.append((mom, ints, D, q))
    lt1, lt2 = -math.log(P.T1), -math.log(P.T2)
    dens = {}
    for name, _, _, _ in graph.edges:
        v = []
        for mom, ints, D, q in data:
            sq = P.dot(mom[name], mom[name])
            v.append(None if sq == 0 else math.log(abs(sq)) - 2 * math.log(D))
        if v[0] is None or v[1] is None:
            return {'exactly on shell': name}
        dens[name] = P.valuation(v[0], v[1], lt1, lt2)
    measure = P.K_MODES[kmode] + P.L_MODES[lmode]
    base = measure - F(sum(dens.values()), 2)
    lower = base
    gluons = [e[0] for e in graph.edges if e[3] not in LINES]
    if gauge:
        gain = 0
        for name in gluons:
            vals = []
            for mom, ints, D, q in data:
                qn = P.dot(mom[name], gauge)
                if qn == 0:
                    return {'singular gauge denominator': name}
                Dt = P.axial(mom[name], gauge)
                vals.append([None if e == 0 else math.log(abs(e)) - 2 * math.log(abs(qn)) for e in Dt.flatten()])
            worst = min(P.valuation(a, b, lt1, lt2) for a, b in zip(*vals) if a is not None and b is not None)
            gain += min(worst, 0)
        lower = lower + F(gain, 2)
    out = {'denominators': dens, 'measure': measure, 'lower bound': lower}
    if force or lower <= 0:
        res = [numerators(graph, mom, ints, D, q, gauge, x, y) for mom, ints, D, q in data]
        best = {'v2+a2': None, 'va': None}
        for pol in range(4):
            for j, name in enumerate(('v2+a2', 'va')):
                a, b = glog(res[0][0][pol][j]), glog(res[1][0][pol][j])
                if a is None or b is None:
                    continue
                val = P.valuation(a - res[0][1], b - res[1][1], lt1, lt2)
                if best[name] is None or val < best[name]:
                    best[name] = val
        out['numerator'] = best
        out['P'] = {n: (None if v is None else base + F(v, 2)) for n, v in best.items()}
    return out


def integrand(graph, kmode, lmode, cplus, cminus, co, T, gauge=None, x=P.X0, y=P.Y0, cperp=0):
    """exact denominators and numerators at t = 1/T, in the format of power.integrand"""
    K, L, q = P.momenta(kmode, lmode, cplus, cminus, co, F(1, T), x, y, cperp)
    mom, ints, D = P.integer_momenta(graph, K, L, q, x, y)
    dens = {name: F(P.dot(mom[name], mom[name]), D * D) for name, _, _, _ in graph.edges}
    res, lognorm = numerators(graph, mom, ints, D, q, gauge, x, y)
    (e1, d1), (e2, d2) = z_polarisations(ints, D, q, x, y)
    norm = D ** (sum(1 for e in graph.edges if e[3] in LINES) + sum(1 for e in graph.edges if e[0].endswith('_in'))) * d1 * d2
    if gauge:
        for name, _, _, parent in graph.edges:
            if parent not in LINES:
                norm *= P.dot(mom[name], gauge) ** 2
    nums = {'v2+a2': [], 'va': []}
    for pol in res:
        for j, name in enumerate(('v2+a2', 'va')):
            nums[name] += [F(pol[j][0], norm), F(pol[j][1], norm)]
    return dens, nums


def all_graphs():
    out = []
    for i, A in enumerate(ZZ_SITES):
        for B in ZZ_SITES[i:]:
            if A == B and A not in LINES:
                continue
            out.append(Graph(A, B))
    return out


def one_loop_check():
    """the quark box at the DPS scaling: P = 0"""
    co = P.coefficients(random.Random(5))
    vals = []
    for T in (P.T1, P.T2):
        lam = F(1, T) ** 2
        K = (P.X0 + lam ** 2 * co['a'], lam ** 2 * co['c'], lam * co['k1'], lam * co['k2'])
        q = (lam * co['q1'], lam * co['q2'])
        base = {'K': P.sud(*K), 'p1': P.sud(F(1), F(0), F(0), F(0)), 'p2': P.sud(F(0), F(1), F(0), F(0)), 'Q1': P.sud(P.X0, P.Y0, *q)}
        D = 1
        for v in base.values():
            for c in v:
                D = D * c.denominator // math.gcd(D, c.denominator)
        i = {s: tuple(int(c * D) for c in v) for s, v in base.items()}
        k, kb = i['K'], P.add(i['p1'], P.scale(-1, i['K']))
        r, rb = P.add(i['Q1'], P.scale(-1, i['K'])), P.add(i['p2'], P.scale(-1, i['Q1']), i['K'])
        (e1, d1), (e2, d2) = z_polarisations(i, D, q, P.X0, P.Y0)
        best = None
        for a, b in itertools.product((1, 2), repeat=2):
            TL, TR = traces([UNIT[a], k, e1, P.scale(-1, r), UNIT[b], rb, e2, P.scale(-1, kb)])
            for z in (gadd(TL, TR), (TR[0] - TL[0], TR[1] - TL[1])):
                g = glog(z)
                if g is not None:
                    best = g if best is None or g > best else best
        den = sum(math.log(abs(P.dot(v, v))) - 2 * math.log(D) for v in (k, kb, r, rb))
        vals.append((best - 4 * math.log(D) - math.log(d1) - math.log(d2), den))
    lt1, lt2 = -math.log(P.T1), -math.log(P.T2)
    return 6 + F(P.valuation(vals[0][0], vals[1][0], lt1, lt2) - P.valuation(vals[0][1], vals[1][1], lt1, lt2), 2)


if __name__ == '__main__':
    import time
    print('gamma traces:', trace_selftest())
    print('one-loop quark box at the DPS scaling: P =', one_loop_check())
    co = P.coefficients(random.Random(1000))
    t0 = time.time()
    for name, lm in (('k|rb', 'soft'), ('k|rb', 'glauber'), ('k|kb', 'c1+'), ('k|r', 'hard'), ('k|leg1', 'c1+'), ('leg1|leg2', 'glauber'), ('k|rb', 'c1+')):
        g = Graph(*name.split('|'))
        for gname, gauge in (('Feynman', None), ('axial', P.AXIAL_N)):
            best = {}
            for cp in (-1, 0, 1):
                for cm in (-1, 0, 1):
                    out = region(g, 'dps', lm, cp, cm, co, gauge)
                    if 'P' not in out:
                        continue
                    _, surf = P.surface(g, 'dps', lm, cp, cm, co)
                    if not surf['pinch']:
                        continue
                    for n, p in out['P'].items():
                        if p is not None and (n not in best or p < best[n]):
                            best[n] = p
            print(f"  {name:10s} {lm:8s} {gname:8s} {dict((n, str(p)) for n, p in best.items())}")
    print('seconds', round(time.time() - t0, 1))
