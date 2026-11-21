#!/usr/bin/env python3
"""Scalings of the two loop momenta as vectors of exponents: which are isolated, which are overlaps
(note, Sec. 8).

Loop momenta in Sudakov components, K = K0 + kappa with K0 = x p1 (the DPS point) or 0, and L:

    kappa = (lambda^a+, lambda^a-, lambda^at),   L = (lambda^b+, lambda^b-, lambda^bt),   q_perp ~ lambda,

v = (a+, a-, at, b+, b-, bt) >= 0, with the routing K -> K + c+ L+ p1 + c- L- p2 + ct L_perp.
Every denominator is 4 P+ P- - P_perp^2 with P+, P-, P_perp linear in kappa, L, q_perp and
constants, so it is a sum of monomials lambda^(e.v + e0) with generic coefficients, and its power is

    val(v) = min over its monomials of (e.v + e0),

a concave piecewise linear function of v. P_den(v) = measure(v) - sum of val(v) is the power of the
integrand without its numerator, relative to the one-loop DPS term up to the numerator power 2.

Flat directions. Let M(v) be the monomials that reach the minimum. A direction u leaves all powers
linear, in both senses, if and only if (e - e').u = 0 for all pairs of monomials of M(v) of every
denominator. These u form a linear space F(v). If F(v) = {0} the scaling is isolated: some
denominator changes its leading terms in every direction. If F(v) is not {0}, the leading
denominators at v are homogeneous under the rescaling of the momentum components by rho^u: v lies
inside an overlap of the scalings at the ends of the flat piece, and the integral of the leading
integrand over the corresponding momentum components has no scale. A direction u that changes a
transverse exponent is regulated dimensionally; one that changes only plus or minus exponents is a
rescaling of a light-cone component alone and needs a rapidity regulator.

The monomial powers are checked against the exact arithmetic of power.py for every graph, named
scaling and routing (selfcheck).
"""
import itertools
import json
import random
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as F
from multiprocessing import Pool

import numpy as np

import power as P
from graphs import Graph, all_graphs, from_name

X0, Y0 = P.X0, P.Y0
# named scalings, exponents of lambda (plus, minus, transverse); base point of K
K_NAMED = {'dps': ((2, 2, 1), 'x'), 'dps_hc': ((1, 1, F(1, 2)), 'x'), 'c1': ((0, 2, 1), '0'), 'c2': ((2, 0, 1), '0'),
           'hard': ((0, 0, 0), '0'), 'soft': ((1, 1, 1), '0')}
L_NAMED = {'hard': (0, 0, 0), 'c1': (0, 2, 1), 'c2': (2, 0, 1), 'hc1': (0, 1, F(1, 2)), 'hc2': (1, 0, F(1, 2)),
           'soft': (1, 1, 1), 'glauber': (2, 2, 1), 'usoft': (2, 2, 2), 'h(1,2,1)': (1, 2, 1), 'h(2,1,1)': (2, 1, 1),
           'h(1,2,3/2)': (1, 2, F(3, 2)), 'h(2,1,3/2)': (2, 1, F(3, 2))}
COMPONENTS = ('a+', 'a-', 'at', 'b+', 'b-', 'bt')


def lname(lmode):
    return lmode[:-1] if lmode[-1] in '+-' and not lmode.startswith('h(') else lmode


def named_vector(kmode, lmode):
    return tuple(F(c) for c in K_NAMED[kmode][0] + L_NAMED[lname(lmode)]), K_NAMED[kmode][1]


def monomials(graph, base, routing, lshift=(0, 0, 0), qshift=(0, 0), gauge_lines=()):
    """for every line: list of (e, e0), e a 6-vector of integers, the power being e.v + e0.
    routing: K -> K + c_i L_i in the components i = plus, minus, transverse; lshift: instead
    L -> L + c'_i kappa_i (a component has one of the two); qshift = (dK, dL): the transverse
    components of K and L are shifted by dK q_perp and dL q_perp.
    gauge_lines: the lines that carry an axial-gauge propagator. For each of them the denominator
    n.q of the gauge is added under the name '<line>#n'; for a gauge vector with plus and minus
    components it is a combination of the plus and the minus component of the line."""
    cp, cm, ct = routing
    if any(a and b for a, b in zip(routing, lshift)):
        raise ValueError('a component is shifted either in K or in L')
    lp_, lm_, lt_ = lshift
    dK, dL = qshift
    out = {}
    for name, _, _, _ in graph.edges:
        m = graph.mom[name]
        cK, cL, c1, c2, cQ = (m.get(s, 0) for s in ('K', 'L', 'p1', 'p2', 'Q1'))
        k0 = X0 if base == 'x' else 0
        # terms of P+, P-, P_perp: (exponent vector, constant exponent)
        unit = lambda i: tuple(1 if j == i else 0 for j in range(6))
        zero = (0,) * 6
        plus, minus, perp = [], [], []
        if cK * k0 + c1 + cQ * X0 != 0:
            plus.append((zero, 0))
        if cK + cL * lp_:
            plus.append((unit(0), 0))
        if cK * cp + cL:
            plus.append((unit(3), 0))
        if c2 + cQ * Y0 != 0:
            minus.append((zero, 0))
        if cK + cL * lm_:
            minus.append((unit(1), 0))
        if cK * cm + cL:
            minus.append((unit(4), 0))
        if cK + cL * lt_:
            perp.append((unit(2), 0))
        if cK * ct + cL:
            perp.append((unit(5), 0))
        if cK * (ct * dL + dK) + cL * dL + cQ:
            perp.append((zero, 1))
        mons = set()
        for (e1, f1) in plus:
            for (e2, f2) in minus:
                mons.add((tuple(a + b for a, b in zip(e1, e2)), f1 + f2))
        for (e1, f1) in perp:
            for (e2, f2) in perp:
                mons.add((tuple(a + b for a, b in zip(e1, e2)), f1 + f2))
        out[name] = sorted(mons)
        if name in gauge_lines:
            out[name + '#n'] = sorted(set(plus) | set(minus))
    return out


def power_of(mons, v):
    return min(sum(a * b for a, b in zip(e, v)) + e0 for e, e0 in mons)


def measure(v):
    return v[0] + v[1] + 2 * v[2] + v[3] + v[4] + 2 * v[5]


def p_den(graph, base, routing, v):
    mons = monomials(graph, base, routing)
    return measure(v) - sum(power_of(m, v) for m in mons.values())


def gauge_lines_of(name, process):
    """the lines of a graph (name as in the row files) that carry a gluon propagator"""
    base, _, tag = name.partition('#')
    g = from_name(base)
    if process.startswith('zz'):
        return tuple(sorted(e[0] for e in g.edges if e[3] not in ('k', 'kb', 'r', 'rb')))
    if tag:
        import power_loops as PL
        return tuple(sorted(PL.outer_gluons(g)))
    return tuple(sorted(e[0] for e in g.edges))


def _nullspace(rows):
    """basis of {u : row.u = 0 for all rows}, exact"""
    M = [list(map(F, r)) for r in rows]
    n = 6
    pivots, r = [], 0
    for c in range(n):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        pivots.append(c)
        r += 1
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for fcol in free:
        u = [F(0)] * n
        u[fcol] = F(1)
        for i, c in enumerate(pivots):
            u[c] = -M[i][fcol]
        den = 1
        for x in u:
            den = den * x.denominator // np.gcd(den, x.denominator)
        basis.append(tuple(int(x * den) for x in u))
    return basis


def parametrisations(v, routing):
    """the (routing, lshift, qshift) that describe the same momenta as the scaling v in the given
    routing and can have different leading terms. In a component where kappa and L are of the same
    order, K may be shifted by L or L by kappa; where one of them is smaller, a shift by it changes
    no leading term, and a shift by the larger one is another region. A transverse momentum of the
    order of q_perp may be shifted by q_perp."""
    options = []
    for i in range(3):
        if v[3 + i] == v[i]:
            options.append([(c, 0) for c in (-1, 0, 1)] + [(0, c) for c in (-1, 1)])
        else:
            options.append([(routing[i], 0)])
    qK = (-1, 0, 1) if v[2] == 1 else (0,)
    qL = (-1, 0, 1) if v[5] == 1 else (0,)
    out = []
    for combo in itertools.product(*options):
        for dK in qK:
            for dL in qL:
                out.append((tuple(c for c, _ in combo), tuple(c for _, c in combo), (dK, dL)))
    return out


def tie_rows(graph, base, routing, v, lshift=(0, 0, 0), qshift=(0, 0), gauge_lines=()):
    rows = []
    for name, ms in monomials(graph, base, routing, lshift, qshift, gauge_lines).items():
        vals = [sum(a * b for a, b in zip(e, v)) + e0 for e, e0 in ms]
        low = min(vals)
        tied = [e for (e, e0), val in zip(ms, vals) if val == low]
        for e in tied[1:]:
            rows.append(tuple(a - b for a, b in zip(e, tied[0])))
    return rows


_kind_cache = {}


def kind_of_scaling(graph, base, routing, v, gauge_lines=()):
    """'isolated': the flat space is {0} in every parametrisation; 'dimensional': some parametrisation
    has a flat direction that changes a transverse exponent; 'rapidity': flat directions exist and
    all of them change plus and minus exponents only. With gauge_lines the denominators n.q of an
    axial gauge are included: the gauge vector is not invariant under a rescaling of the plus and
    minus components, so that it removes flat directions."""
    v = tuple(F(c) for c in v)
    key = (graph.name, base, v, tuple(c if v[3 + i] != v[i] else 0 for i, c in enumerate(routing)), tuple(gauge_lines))
    if key not in _kind_cache:
        flat, kind = False, None
        for c, ls, qs in parametrisations(v, routing):
            rows = tie_rows(graph, base, c, v, ls, qs, gauge_lines)
            if rows and np.linalg.matrix_rank(np.array(rows, dtype=float)) == 6:
                continue
            flat = True
            if any(regulator(u) == 'dimensional' for u in _nullspace(rows)):
                kind = 'dimensional'
                break
        _kind_cache[key] = kind or ('rapidity' if flat else 'isolated')
    return _kind_cache[key]


def flat_space(graph, base, routing, v, lshift=(0, 0, 0), qshift=(0, 0)):
    """basis of F(v) and, for each line, its power at v"""
    mons = monomials(graph, base, routing, lshift, qshift)
    rows = []
    powers = {}
    for name, ms in mons.items():
        vals = [sum(a * b for a, b in zip(e, v)) + e0 for e, e0 in ms]
        low = min(vals)
        powers[name] = low
        tied = [e for (e, e0), val in zip(ms, vals) if val == low]
        for e in tied[1:]:
            rows.append(tuple(a - b for a, b in zip(e, tied[0])))
    return _nullspace(rows), powers


def ends_of_flat(graph, base, routing, v):
    """for a scaling with a flat direction of rapidity type: the scalings at which the flat piece
    ends, in both senses (a denominator changes its leading terms there, or an exponent reaches 0).
    Returns names like 'dps + c1' or the exponents."""
    out = set()
    for c, ls, qs in parametrisations(v, routing):
        rows = tie_rows(graph, base, c, v, ls, qs)
        basis = _nullspace(rows)
        if len(basis) != 1 or regulator(basis[0]) != 'rapidity':
            continue
        mons = monomials(graph, base, c, ls, qs)
        for sign in (1, -1):
            u = [sign * x for x in basis[0]]
            best = None
            for i in range(6):                                # an exponent reaches zero
                if u[i] < 0:
                    s = F(v[i]) / -u[i]
                    best = s if best is None or s < best else best
            for ms in mons.values():
                vals = [sum(a * b for a, b in zip(e, v)) + e0 for e, e0 in ms]
                low = min(vals)
                slope = min(sum(a * b for a, b in zip(e, u)) for (e, e0), val in zip(ms, vals) if val == low)
                for (e, e0), val in zip(ms, vals):
                    sl = sum(a * b for a, b in zip(e, u))
                    if val > low and sl < slope:
                        s = F(val - low) / (slope - sl)
                        best = s if best is None or s < best else best
            if best is None:
                out.add('unbounded')
                continue
            w = tuple(F(a) + best * b for a, b in zip(v, u))
            k = [n for n, (e, b_) in K_NAMED.items() if tuple(map(F, e)) == w[:3] and b_ == base]
            l = [n for n, e in L_NAMED.items() if tuple(map(F, e)) == w[3:]]
            out.add((k[0] if k else str([str(x) for x in w[:3]])) + ' + ' + (l[0] if l else str([str(x) for x in w[3:]])))
    return sorted(out)


def regulator(u):
    return 'dimensional' if u[2] or u[5] else 'rapidity'


def selfcheck(names=None, verbose=False):
    """the monomial powers against the exact powers of power.region, for every named scaling"""
    co = P.coefficients(random.Random(1000))
    n = 0
    for g in (all_graphs() if names is None else [Graph(*s.split('|')) for s in names]):
        for kmode in P.K_MODES:
            for lmode in P.L_MODES:
                v, base = named_vector(kmode, lmode)
                for cp, cm, ct in P.routings(kmode, lmode):
                    out = P.region(g, kmode, lmode, cp, cm, co, want_numerator=False, cperp=ct)
                    if 'denominators' not in out:
                        continue
                    mons = monomials(g, base, (cp, cm, ct))
                    for name, p in out['denominators'].items():            # powers of t = lambda^(1/2)
                        if 2 * power_of(mons[name], v) != p:
                            raise ArithmeticError(f'{g.name} {kmode} {lmode} {(cp, cm, ct)} line {name}: '
                                                  f'monomials {2 * power_of(mons[name], v)}, exact {p}')
                    if out['lower bound'] != p_den(g, base, (cp, cm, ct), v):
                        raise ArithmeticError('measure')
                    n += 1
    if verbose:
        print('monomial powers agree with the exact arithmetic in', n, 'regions')
    return n


# ---------------------------------------------------------------------------------------------
# grid of exponent vectors: isolated scalings with P_den <= 0
# ---------------------------------------------------------------------------------------------
def grid(top, step=F(1, 2)):
    n = int(top / step) + 1
    axes = [np.arange(n, dtype=np.int64)] * 6            # in units of the step
    return np.stack(np.meshgrid(*axes, indexing='ij'), axis=-1).reshape(-1, 6)


def isolated_on_grid(graph, base, routing, V, unit=2):
    """grid points (integers, exponent = entry / unit) with P_den <= 0 whose flat space is {0}"""
    mons = monomials(graph, base, routing)
    meas = V @ np.array([1, 1, 2, 1, 1, 2], dtype=np.int64)
    total = np.zeros(len(V), dtype=np.int64)
    per_line = []
    for name, ms in mons.items():
        E = np.array([e for e, _ in ms], dtype=np.int64)
        e0 = np.array([unit * c for _, c in ms], dtype=np.int64)
        vals = V @ E.T + e0                              # points x monomials
        low = vals.min(axis=1)
        total += low
        per_line.append((E, vals, low))
    cand = np.nonzero(meas - total <= 0)[0]
    if len(cand) == 0:
        return cand, cand
    G = np.zeros((len(cand), 6, 6), dtype=np.int64)
    for E, vals, low in per_line:
        w = (vals[cand] == low[cand][:, None]).astype(np.int64)
        s0 = w.sum(axis=1)
        s1 = w @ E
        s2 = np.einsum('pm,mi,mj->pij', w, E, E)
        G += s0[:, None, None] * s2 - s1[:, :, None] * s1[:, None, :]
    rank = np.linalg.matrix_rank(G.astype(float))
    return cand, cand[rank == 6]


def describe(v, unit=2):
    v = tuple(F(int(c), unit) for c in v)
    k = [n for n, (e, _) in K_NAMED.items() if tuple(map(F, e)) == v[:3]]
    l = [n for n, e in L_NAMED.items() if tuple(map(F, e)) == v[3:]]
    return v, k, l


def equivalent(v, routing):
    """the routings that describe the same momenta as (v, routing): a shift of a component of K by
    the same component of L changes nothing where that component of L is not larger than that of K"""
    free = [i for i in range(3) if v[3 + i] >= v[i]]
    out = []
    for choice in itertools.product((-1, 0, 1), repeat=len(free)):
        c = list(routing)
        for i, val in zip(free, choice):
            c[i] = val
        out.append(tuple(c))
    return out


def work(name):
    """isolated scalings of one graph on the grid with P_den <= 0. First pass, vectorised: flat space
    {0} in the given routing. Second pass, exact: flat space {0} in every parametrisation of the
    same momenta (shifts of K by L, of L by kappa, of the transverse momenta by q_perp)."""
    g = from_name(name)
    V = grid(TOP)
    found = defaultdict(set)
    ncand = 0
    for base in ('x', '0'):
        for routing in itertools.product((-1, 0, 1), repeat=3):
            cand, iso = isolated_on_grid(g, base, routing, V)
            ncand += len(cand)
            for i in iso:
                found[(base, tuple(int(c) for c in V[i]))].add(routing)
    first, final = [], []
    for (base, v2), routings in sorted(found.items()):
        v = tuple(F(c, 2) for c in v2)
        for c in sorted(routings):
            if c != min(equivalent(v, c)):
                continue
            first.append((base, v2, c))
            if kind_of_scaling(g, base, c, v) == 'isolated':
                final.append((base, v2, c))
    return name, ncand, first, final


TOP = 3

def scan_grid(top=3, extra=()):
    global TOP
    TOP = top
    names = [g.name for g in all_graphs()] + list(extra)
    with Pool(2) as pool:
        parts = pool.map(work, names, chunksize=1)
    first, final = defaultdict(set), defaultdict(set)
    for name, ncand, f1, f2 in parts:
        for base, v, c in f1:
            first[(base, v)].add(name)
        for base, v, c in f2:
            final[(base, v)].add(name)
    return {'graphs': len(names), 'top': top, 'grid points per graph, base point and routing': (2 * top + 1) ** 6,
            'grid points with P_den <= 0': sum(n for _, n, _, _ in parts),
            'isolated in the routing of the scan': [row(k, v) for k, v in sorted(first.items())],
            'isolated in every parametrisation': [row(k, v) for k, v in sorted(final.items())]}


def row(key, names):
    base, v2 = key
    v, k, l = describe(v2)
    return {'base point of K': 'x p1' if base == 'x' else '0', 'K': [str(c) for c in v[:3]], 'L': [str(c) for c in v[3:]],
            'named K': k, 'named L': l, 'graphs': len(names)}


if __name__ == '__main__':
    t0 = time.time()
    n = selfcheck(verbose=True)
    extra = []
    try:
        with open('labellings.json') as f:
            extra = sorted({e['graph'] for e in json.load(f)['graphs with other loop momenta']})
    except FileNotFoundError:
        pass
    out = scan_grid(3, extra)
    out['regions in which the monomial powers were checked against exact arithmetic'] = n
    out['seconds'] = round(time.time() - t0, 1)
    with open(sys.argv[1] if len(sys.argv) > 1 else 'scalings.json', 'w') as f:
        json.dump(out, f, indent=1)
    print(out['graphs'], 'graph parametrisations; grid points with P_den <= 0:', out['grid points with P_den <= 0'])
    for key in ('isolated in the routing of the scan', 'isolated in every parametrisation'):
        print(key + ':', len(out[key]))
        for r in out[key]:
            print(f"   K = {r['base point of K']} + {r['K']} {r['named K']}   L = {r['L']} {r['named L']}   graphs {r['graphs']}")
    print('seconds', out['seconds'])
