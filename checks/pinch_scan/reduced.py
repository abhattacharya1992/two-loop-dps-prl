#!/usr/bin/env python3
"""Reduced diagrams of g g -> S1 S2 at p_T = 0 with at most two loops, decided by exact LPs.

Kinematics (Sudakov components along p1 and p2): p1 = (1, 0), p2 = (0, 1), Q1 = (x, y),
Q2 = (1-x, 1-y), all transverse momenta zero, 0 < x, y < 1.

A reduced diagram R is a connected multigraph. Its vertices are QCD vertices or contracted (hard)
subgraphs; the four external legs p1, p2 (incoming) and S1, S2 (outgoing) are attached to vertices,
possibly to the same one. Each line of R is an on-shell massless line with a non-zero momentum and
a positive Feynman parameter; by the transverse Landau equations (note, Lemma T) it is collinear to
p1 (type 1, momentum z p1) or to p2 (type 2, momentum z p2), z > 0 along its orientation. Soft
lines are not lines of R. A vertex with two lines and no leg can be removed without changing the
problem, so every vertex has (lines + legs) >= 3; then a diagram with cycle rank L has at most
2 + 2L vertices, and the list of diagrams with L <= 2 is finite.

For a diagram with typed, oriented lines the conditions for a pinch with positive Feynman
parameters are linear (Coleman-Norton):

  flow(+):  the type-1 lines carry fractions z_e > 0 of p1 conserved at every vertex, with supply 1
            at the vertex of p1 and demands x and 1-x at the vertices of S1 and S2;
  flow(-):  the same for the type-2 lines with p2, y and 1-y;
  CN:       positions (X+_v, X-_v) with X+ increasing and X- constant along a type-1 line, X-
            increasing and X+ constant along a type-2 line (the displacement is alpha_e k_e).

Each is a linear programme "maximise t" with z_e >= t (or displacement >= t) and t <= 1; there is a
pinch if and only if all three optima are positive. Every verdict carries a certificate that is
checked with exact arithmetic by lp_exact.verify_*: a feasible point, a dual solution bounding t by
a non-positive number, or a Farkas vector. Certificates come from the exact simplex or, for the
flows, from a vertex whose lines all point the same way (a one-line dual solution); a sample of the
latter is solved again by the simplex, and a sample of all programmes by HiGHS.
"""
import itertools
import random
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F

import lp_exact as lp

LEGS = ('p1', 'p2', 'S1', 'S2')
MAX_LOOPS = 2


# ---------------------------------------------------------------------------------------------
# enumeration of the undirected diagrams
# ---------------------------------------------------------------------------------------------
def set_partitions(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for part in set_partitions(rest):
        yield [[first]] + part
        for i in range(len(part)):
            yield part[:i] + [[first] + part[i]] + part[i + 1:]


def connected(V, edges):
    seen, stack = {0}, [0]
    adj = defaultdict(set)
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    while stack:
        v = stack.pop()
        for w in adj[v]:
            if w not in seen:
                seen.add(w)
                stack.append(w)
    return len(seen) == V


def multigraphs(V, E, nlegs):
    """edge multisets on V vertices (loops allowed), connected, every vertex with lines + legs >= 3"""
    slack = 2 * E + 4 - 3 * V
    if V == 1:
        yield tuple([(0, 0)] * E)
        return
    if slack < 0:
        return
    cap = [slack + 3 - nlegs[v] for v in range(V)]
    pairs = [(i, j) for i in range(V) for j in range(i, V)]
    deg = [0] * V
    edges = []

    def rec(idx, remaining):
        if remaining == 0:
            if all(deg[v] + nlegs[v] >= 3 for v in range(V)) and connected(V, edges):
                yield tuple(edges)
            return
        if idx == len(pairs):
            return
        i, j = pairs[idx]
        inc = 2 if i == j else 1
        m = 0
        yield from rec(idx + 1, remaining)
        while m < remaining:
            if (i == j and deg[i] + 2 > cap[i]) or (i != j and (deg[i] + 1 > cap[i] or deg[j] + 1 > cap[j])):
                break
            m += 1
            deg[i] += inc if i == j else 1
            if i != j:
                deg[j] += 1
            edges.append((i, j))
            yield from rec(idx + 1, remaining - m)
        for _ in range(m):
            edges.pop()
            deg[i] -= inc if i == j else 1
            if i != j:
                deg[j] -= 1

    yield from rec(0, E)


def diagrams():
    """all diagrams with cycle rank <= MAX_LOOPS, up to renaming of the vertices without legs"""
    out = []
    for part in set_partitions(list(LEGS)):
        part = sorted((sorted(b, key=LEGS.index) for b in part), key=lambda b: LEGS.index(b[0]))
        b = len(part)
        where = {leg: v for v, block in enumerate(part) for leg in block}
        for n0 in range(0, 2 + 2 * MAX_LOOPS - b + 1):
            V = b + n0
            nlegs = [len(block) for block in part] + [0] * n0
            for L in range(MAX_LOOPS + 1):
                E = V - 1 + L
                seen = set()
                for edges in multigraphs(V, E, nlegs):
                    best = None
                    for perm in itertools.permutations(range(b, V)):
                        p = list(range(b)) + list(perm)
                        key = tuple(sorted(tuple(sorted((p[i], p[j]))) for i, j in edges))
                        if best is None or key < best:
                            best = key
                    if best in seen:
                        continue
                    seen.add(best)
                    out.append({'V': V, 'legs': dict(where), 'edges': list(best), 'loops': L, 'free': list(range(b, V))})
    return out


# ---------------------------------------------------------------------------------------------
# the linear programmes
# ---------------------------------------------------------------------------------------------
def demands(diagram, x, y):
    V, legs = diagram['V'], diagram['legs']
    dp, dm = [F(0)] * V, [F(0)] * V
    dp[legs['p1']] -= 1
    dp[legs['S1']] += x
    dp[legs['S2']] += 1 - x
    dm[legs['p2']] -= 1
    dm[legs['S1']] += y
    dm[legs['S2']] += 1 - y
    return dp, dm


def flow_programme(V, arcs, demand):
    n = len(arcs)
    A_eq, b_eq = [], []
    for v in range(V):
        row = [F(0)] * (n + 1)
        for e, (t, h) in enumerate(arcs):
            if h == v:
                row[e] += 1
            if t == v:
                row[e] -= 1
        A_eq.append(row)
        b_eq.append(demand[v])
    A_ub, b_ub = [], []
    for e in range(n):
        row = [F(0)] * (n + 1)
        row[e], row[n] = F(-1), F(1)
        A_ub.append(row)
        b_ub.append(F(0))
    A_ub.append([F(0)] * n + [F(1)])
    b_ub.append(F(1))
    c = [F(0)] * n + [F(1)]
    return c, A_eq, b_eq, A_ub, b_ub


def local_certificate(V, arcs, demand):
    """a vertex whose lines all point the same way against its demand: a dual solution of the flow LP"""
    n = len(arcs)
    for v in range(V):
        signs = [(e, 1 if h == v else -1) for e, (t, h) in enumerate(arcs) if (t == v) != (h == v)]
        if not signs:
            if demand[v] != 0:
                mu = [F(0)] * V
                mu[v] = F(-1) if demand[v] > 0 else F(1)
                return 'farkas', mu, [F(0)] * (n + 1)
            continue
        s = signs[0][1]
        if all(sg == s for _, sg in signs) and s * demand[v] <= 0:
            d = len(signs)
            mu = [F(0)] * V
            mu[v] = F(s, d)
            nu = [F(0)] * (n + 1)
            for e, _ in signs:
                nu[e] = F(1, d)
            return 'bound', mu, nu
    return None


def check_local(V, arcs, demand, cert):
    """the dual constraints of the flow LP for a one-vertex certificate, evaluated directly:
    column of z_e: mu_tail-head part minus nu_e = 0; column of t: sum of nu = 1 (bound) or 0
    (Farkas); value mu.demand <= 0 (bound) or < 0 (Farkas)"""
    kind, mu, nu = cert
    n = len(arcs)
    if any(v < 0 for v in nu):
        raise ArithmeticError('negative multiplier')
    for e, (t, h) in enumerate(arcs):
        if mu[h] - mu[t] - nu[e] != 0:
            raise ArithmeticError('dual constraint of a line')
    value = sum((mu[v] * demand[v] for v in range(V)), F(0)) + nu[n]
    if kind == 'bound':
        if sum(nu, F(0)) != 1 or value > 0:
            raise ArithmeticError('one-vertex bound')
    elif sum(nu, F(0)) != 0 or not value < 0:
        raise ArithmeticError('one-vertex Farkas vector')


class Stats(Counter):
    pass


def decide_flow(V, arcs, demand, stats, rng=None, resolve=0.0):
    """(True, z) or (False, None); every verdict verified exactly"""
    cert = local_certificate(V, arcs, demand)
    if cert is not None:
        check_local(V, arcs, demand, cert)
        stats['flow LPs decided by a one-vertex certificate'] += 1
        if rng is not None and rng.random() < resolve:
            prog = flow_programme(V, arcs, demand)
            kind, mu, nu = cert
            if kind == 'farkas':
                lp.verify_farkas(prog[1], prog[2], prog[3], prog[4], mu, nu, len(prog[0]))
            elif lp.verify_bound(*prog, mu, nu) > 0:
                raise ArithmeticError('local certificate does not bound t by zero')
            out = lp.solve_checked(*prog)
            if out['status'] == 'optimal' and out['value'] > 0:
                raise ArithmeticError('simplex contradicts a one-vertex certificate')
            stats['one-vertex certificates re-verified generically and by the simplex'] += 1
        return False, None
    prog = flow_programme(V, arcs, demand)
    out = lp.solve_checked(*prog)
    stats['flow LPs decided by the simplex'] += 1
    if out['status'] == 'infeasible' or out['value'] <= 0:
        stats['flow LPs without a positive solution, simplex'] += 1
        return False, None
    return True, out['u'][:-1]


def cn_programme(V, arcs1, arcs2):
    n = 2 * V + 1
    A_eq, b_eq, A_ub, b_ub = [], [], [], []
    for (arcs, inc, const) in ((arcs1, 0, V), (arcs2, V, 0)):
        for t, h in arcs:
            row = [F(0)] * n
            row[inc + t] += 1
            row[inc + h] -= 1
            row[2 * V] = F(1)
            A_ub.append(row)
            b_ub.append(F(0))
            row = [F(0)] * n
            row[const + h] += 1
            row[const + t] -= 1
            A_eq.append(row)
            b_eq.append(F(0))
    A_ub.append([F(0)] * (2 * V) + [F(1)])
    b_ub.append(F(1))
    return [F(0)] * (2 * V) + [F(1)], A_eq, b_eq, A_ub, b_ub


def decide_cn(V, arcs1, arcs2, stats):
    out = lp.solve_checked(*cn_programme(V, arcs1, arcs2))
    stats['Coleman-Norton LPs (simplex)'] += 1
    if out['status'] != 'optimal':
        raise ArithmeticError('the Coleman-Norton programme is always feasible')
    if out['value'] <= 0:
        return False, None
    return True, (out['u'][:V], out['u'][V:2 * V])


# ---------------------------------------------------------------------------------------------
# independent check of a solution: momenta, Feynman parameters, Landau loop equations
# ---------------------------------------------------------------------------------------------
def cycle_basis(V, edges):
    """cycles of a spanning forest; the lines need not connect all vertices (a vertex can be joined
    to the rest by soft lines only, which are not lines of the reduced diagram)"""
    parent = {}
    tree = set()
    adj = defaultdict(list)
    for e, (i, j) in enumerate(edges):
        adj[i].append((j, e))
        adj[j].append((i, e))
    for root in range(V):
        if root in parent:
            continue
        parent[root] = None
        order = [root]
        for v in order:
            for w, e in adj[v]:
                if w not in parent:
                    parent[w] = (v, e)
                    tree.add(e)
                    order.append(w)

    def path_to_root(v):
        path = []
        while parent[v] is not None:
            u, e = parent[v]
            path.append((e, v, u))                         # traversed from v to u
            v = u
        return path

    cycles = []
    for e, (i, j) in enumerate(edges):
        if e in tree:
            continue
        cyc = Counter()
        cyc[e] += 1                                         # traverse e from i to j
        for (f, a, b) in path_to_root(j):
            cyc[f] += 1 if edges[f] == (a, b) else -1      # edges[f] stored as (tail, head)
        for (f, a, b) in path_to_root(i):
            cyc[f] -= 1 if edges[f] == (a, b) else -1
        cycles.append({f: s for f, s in cyc.items() if s})
    return cycles


def check_point(diagram, arcs, types, z, pos, x, y):
    """momentum conservation, positive parameters, and the Landau equations on a cycle basis"""
    V, legs = diagram['V'], diagram['legs']
    mom = [(z[e], F(0)) if types[e] == 1 else (F(0), z[e]) for e in range(len(arcs))]
    if any(v <= 0 for v in z):
        raise ArithmeticError('momentum fraction not positive')
    ext = [[F(0), F(0)] for _ in range(V)]
    ext[legs['p1']][0] += 1
    ext[legs['p2']][1] += 1
    for leg, q in (('S1', (x, y)), ('S2', (1 - x, 1 - y))):
        ext[legs[leg]][0] -= q[0]
        ext[legs[leg]][1] -= q[1]
    for v in range(V):
        for c in (0, 1):
            total = ext[v][c] + sum(mom[e][c] for e, (t, h) in enumerate(arcs) if h == v) \
                - sum(mom[e][c] for e, (t, h) in enumerate(arcs) if t == v)
            if total != 0:
                raise ArithmeticError('momentum not conserved')
    xp, xm = pos
    alpha = []
    for e, (t, h) in enumerate(arcs):
        d = (xp[h] - xp[t], xm[h] - xm[t])
        if types[e] == 1:
            if d[1] != 0 or d[0] <= 0:
                raise ArithmeticError('displacement of a type-1 line')
            alpha.append(d[0] / z[e])
        else:
            if d[0] != 0 or d[1] <= 0:
                raise ArithmeticError('displacement of a type-2 line')
            alpha.append(d[1] / z[e])
    if any(a <= 0 for a in alpha):
        raise ArithmeticError('Feynman parameter not positive')
    for cyc in cycle_basis(V, arcs):
        for c in (0, 1):
            if sum(s * alpha[e] * mom[e][c] for e, s in cyc.items()) != 0:
                raise ArithmeticError('Landau loop equation violated')
    return alpha


# ---------------------------------------------------------------------------------------------
# the structural statement of the general argument, as a predicate that uses no LP
# ---------------------------------------------------------------------------------------------
def _reach(start, arcs):
    out = defaultdict(list)
    for t, h in arcs:
        out[t].append(h)
    seen, stack = set(start), list(start)
    while stack:
        v = stack.pop()
        for w in out[v]:
            if w not in seen:
                seen.add(w)
                stack.append(w)
    return seen


def _acyclic(arcs):
    nodes = {v for a in arcs for v in a}
    indeg = Counter(h for _, h in arcs)
    out = defaultdict(list)
    for t, h in arcs:
        if t == h:
            return False
        out[t].append(h)
    stack = [v for v in nodes if indeg[v] == 0]
    done = 0
    while stack:
        v = stack.pop()
        done += 1
        for w in out[v]:
            indeg[w] -= 1
            if indeg[w] == 0:
                stack.append(w)
    return done == len(nodes)


def general_argument(diagram, arcs1, arcs2):
    """None if the general argument excludes a pinch, else 'DPS' or 'SPS' (note, Sec. 1)"""
    legs = diagram['legs']
    a1, a2, b1, b2 = legs['p1'], legs['p2'], legs['S1'], legs['S2']
    hard = {b1, b2}
    touched1 = {v for a in arcs1 for v in a}
    touched2 = {v for a in arcs2 for v in a}
    if any(t in hard for t, h in arcs1 + arcs2):
        return None                                         # an on-shell line leaves a hard vertex
    if (touched1 & touched2) - hard:
        return None                                         # the jets meet outside the hard vertices
    for arcs, a in ((arcs1, a1), (arcs2, a2)):
        if not arcs:
            continue
        if not _acyclic(arcs):
            return None
        forward = _reach([a], arcs)
        backward = _reach(hard, [(h, t) for t, h in arcs])
        if any(t not in forward or h not in backward for t, h in arcs):
            return None                                     # a line off the paths from the gluon to a hard vertex
    if b1 != b2:
        if a1 in hard or a2 in hard or a1 == a2:
            return None
        for arcs in (arcs1, arcs2):
            heads = {h for _, h in arcs}
            if b1 not in heads or b2 not in heads:
                return None                                 # each hard vertex is fed by both jets
        return 'DPS'
    b = b1
    if (a1 == b) != (not arcs1) or (a2 == b) != (not arcs2):
        return None
    if a1 == a2 and a1 != b:
        return None
    return 'SPS'


# ---------------------------------------------------------------------------------------------
# the scan
# ---------------------------------------------------------------------------------------------
def orientations(edges, subset):
    """orientations of the lines of a subset; a loop line has one orientation"""
    choices = [[e] if e[0] == e[1] else [e, (e[1], e[0])] for e in (edges[i] for i in subset)]
    return [tuple(o) for o in itertools.product(*choices)]


def scan(diagram, x, y, stats, rng, resolve):
    """every typed, oriented version of one diagram, decided by the LPs and, independently, by the
    predicate of the general argument; the two must agree on every version"""
    V, edges = diagram['V'], diagram['edges']
    E = len(edges)
    dp, dm = demands(diagram, x, y)
    pinches = []
    for mask in range(1 << E):
        s1 = [i for i in range(E) if mask >> i & 1]
        s2 = [i for i in range(E) if not mask >> i & 1]
        all1, all2 = orientations(edges, s1), orientations(edges, s2)
        good1, good2 = {}, {}
        for o in all1:
            ok, z = decide_flow(V, list(o), dp, stats, rng, resolve)
            if ok:
                good1[o] = z
        for o in all2:
            ok, z = decide_flow(V, list(o), dm, stats, rng, resolve)
            if ok:
                good2[o] = z
        for o1 in all1:
            for o2 in all2:
                stats['typed and oriented diagrams'] += 1
                allowed = general_argument(diagram, list(o1), list(o2))
                pinch, pos = False, None
                if o1 in good1 and o2 in good2:
                    stats['versions with positive flows of both types'] += 1
                    pinch, pos = decide_cn(V, list(o1), list(o2), stats)
                if pinch != (allowed is not None):
                    raise ArithmeticError(f'LP and general argument disagree: {diagram} {o1} {o2} LP={pinch} argument={allowed}')
                if pinch:
                    pinches.append((list(o1), list(o2), good1[o1], good2[o2], pos, allowed))
    return pinches


def run(x, y, seed=20261113, resolve=0.02, limit=None, verbose=True):
    stats = Stats()
    rng = random.Random(seed)
    found = []
    ds = diagrams()
    stats['diagrams'] = len(ds)
    for L in range(MAX_LOOPS + 1):
        stats[f'diagrams with cycle rank {L}'] = sum(1 for d in ds if d['loops'] == L)
    for n, d in enumerate(ds if limit is None else ds[:limit]):
        for arcs1, arcs2, z1, z2, pos, kind in scan(d, x, y, stats, rng, resolve):
            arcs = arcs1 + arcs2
            types = [1] * len(arcs1) + [2] * len(arcs2)
            alpha = check_point(d, arcs, types, list(z1) + list(z2), pos, x, y)
            stats['pinches (typed, oriented diagrams with positive parameters)'] += 1
            stats[f'pinches of type {kind}'] += 1
            found.append({'diagram': d, 'arcs1': arcs1, 'arcs2': arcs2, 'kind': kind,
                          'z': [str(v) for v in list(z1) + list(z2)], 'alpha': [str(a) for a in alpha]})
        if verbose and n % 200 == 0:
            print(f'  {n}/{len(ds)} diagrams, {stats["pinches (typed, oriented diagrams with positive parameters)"]} pinches',
                  file=sys.stderr, flush=True)
    return stats, found


if __name__ == '__main__':
    ds = diagrams()
    by = Counter((d['loops'], d['V']) for d in ds)
    print(len(ds), 'diagrams;', sorted(by.items()))
    print('typed and oriented versions:', sum(4 ** sum(1 for e in d['edges'] if e[0] != e[1]) * 2 ** sum(1 for e in d['edges'] if e[0] == e[1]) for d in ds))
    print('flow programmes (upper bound):', sum(2 * 3 ** len(d['edges']) for d in ds))
