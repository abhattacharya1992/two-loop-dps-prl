#!/usr/bin/env python3
"""Closed ghost and quark loops in the gluon graphs of g g -> H H and g g -> A A (note, Sec. 6).

A graph of graphs.py has a closed loop of QCD vertices only if one of its cycles passes through
three-gluon vertices alone: the self-energy bubbles k|k, kb|kb, r|r, rb|rb, the triangles at the
two splitting vertices (k|kb, k|leg1, kb|leg1 and r|rb, r|leg2, rb|leg2; each triple is one
topology under three names) and the box T1|T2. In these graphs the gluons of the cycle are
replaced by

  ghosts          vertex factor: the momentum of the outgoing ghost; no propagator numerator.
                  Covariant gauge only: in an axial gauge the ghosts decouple.
  massless quarks vertex gamma^mu, propagator numerator the slashed momentum; the trace is taken
                  with the two-component matrices of power_zz.py.

Both orientations of the loop are evaluated as separate entries. The denominators, the regions and
the limit lambda -> 0 are those of the gluon graph, so only the numerator changes.
"""
import itertools
import random
from fractions import Fraction as F

import numpy as np

import power as P
import power_zz as Z
from graphs import Graph, all_graphs

KINDS = ('ghost', 'quark')


def qcd_cycle(graph):
    """the cycle through three-gluon vertices only, as [(vertex, line to the next vertex, sign)],
    sign = +1 if the line is stored from this vertex to the next; None if there is none"""
    edges = graph.edges
    found = []
    for mask in range(1, 1 << len(edges)):
        sub = [e for i, e in enumerate(edges) if mask >> i & 1]
        deg = {}
        for _, t, h, _ in sub:
            deg[t] = deg.get(t, 0) + 1
            deg[h] = deg.get(h, 0) + 1
        if any(d != 2 for d in deg.values()) or any(graph.vtype[v] != 'g3' for v in deg):
            continue
        # connected: walk around
        start = sorted(deg)[0]
        walk, v, used = [], start, set()
        while True:
            step = [e for e in sub if e[0] not in used and v in (e[1], e[2])]
            if not step:
                break
            e = step[0]
            used.add(e[0])
            nxt = e[2] if e[1] == v else e[1]
            walk.append((v, e[0], 1 if e[1] == v else -1))
            v = nxt
        if len(used) == len(sub) and v == start:
            found.append(walk)
    if len(found) > 1:
        raise ArithmeticError('more than one cycle of three-gluon vertices')
    return found[0] if found else None


def loop_graphs():
    return [g for g in all_graphs() if qcd_cycle(g) is not None]


def _override(graph, mom, ext, gauge, kind, orientation):
    walk = qcd_cycle(graph)
    cyc_edges = {name for _, name, _ in walk}
    if orientation < 0:                                  # reversed: vertex i is followed by the previous line
        n = len(walk)
        walk = [(walk[(-i) % n][0], walk[(-i - 1) % n][1], -walk[(-i - 1) % n][2]) for i in range(n)]
    flow = [P.scale(s, mom[name]) for _, name, s in walk]            # momentum from vertex i to vertex i+1
    outer = []
    for v, _, _ in walk:
        free = [l for l, _ in P.slots_of(graph, v, mom, ext, gauge) if l.split('#')[0] not in cyc_edges]
        if len(free) != 1:
            raise ArithmeticError('a vertex of the cycle with more than one outer gluon')
        outer.append(free[0])
    special = {}
    if kind == 'ghost':
        for (v, _, _), q, label in zip(walk, flow, outer):
            special[v] = (np.array(q, dtype=object), [label])
    elif kind == 'quark':
        n = len(walk)
        T = np.zeros((4,) * n, dtype=object)
        for idx in itertools.product(range(4), repeat=n):
            chain = []
            for i in range(n):
                chain += [Z.UNIT[idx[i]], flow[i]]
            TL, TR = Z.traces(chain)
            tot = Z.gadd(TL, TR)
            if tot[1] != 0:
                raise ArithmeticError('the vector trace is real')
            sign = 1
            for i in idx:                                # a slashed unit vector is gamma with a lower index
                sign *= P.ETA[i]
            T[idx] = sign * tot[0]
        for i, (v, _, _) in enumerate(walk):
            special[v] = (T, outer) if i == 0 else None
    else:
        raise ValueError(kind)
    return special, cyc_edges


def numerator_function(kind, orientation, model='H'):
    def num(graph, mom, ext, gauge=None):
        if kind == 'ghost' and gauge:
            raise ValueError('no ghost loop in an axial gauge')
        return P.numerators(graph, mom, ext, gauge, model, _override(graph, mom, ext, gauge, kind, orientation))
    return num


def outer_gluons(graph):
    cyc = {name for _, name, _ in qcd_cycle(graph)}
    return [e[0] for e in graph.edges if e[0] not in cyc]


def variants(gauge):
    """(tag, kind, orientation) of the loops that exist in this gauge"""
    kinds = ('quark',) if gauge else KINDS
    return [(f'{kind}{"+" if o > 0 else "-"}', kind, o) for kind in kinds for o in (1, -1)]


def bubble_check():
    """Ward identity of the quark bubble with arbitrary integer momenta (l and l - q in the loop):
    q_mu Tr[gamma^mu l-slash gamma^nu (l-q)-slash] = 4 [l^2 (l-q)^nu - (l-q)^2 l^nu],
    from q-slash = l-slash - (l-q)-slash; it tests the trace and the position of the indices"""
    rng = random.Random(9)
    q = tuple(rng.randint(-9, 9) for _ in range(4))
    l = tuple(rng.randint(-9, 9) for _ in range(4))
    T = np.zeros((4, 4), dtype=object)
    for m in range(4):
        for n in range(4):
            TL, TR = Z.traces([Z.UNIT[m], l, Z.UNIT[n], P.add(l, P.scale(-1, q))])
            T[m][n] = P.ETA[m] * P.ETA[n] * Z.gadd(TL, TR)[0]
    con = [sum(P.ETA[m] * q[m] * T[m][n] for m in range(4)) for n in range(4)]
    l2, lq2 = P.dot(l, l), P.dot(P.add(l, P.scale(-1, q)), P.add(l, P.scale(-1, q)))
    want = [4 * (l2 * (l[n] - q[n]) - lq2 * l[n]) for n in range(4)]
    if con != want:
        raise ArithmeticError('Ward identity of the quark bubble')
    return True


if __name__ == '__main__':
    print('Ward identity of the quark bubble:', bubble_check())
    gs = loop_graphs()
    print(len(gs), 'graphs with a closed loop of three-gluon vertices:')
    for g in gs:
        print('  ', g.name, [(v, e) for v, e, s in qcd_cycle(g)])
    co = P.coefficients(random.Random(1000))
    for name, lmode in (('k|k', 'c1+'), ('k|kb', 'c1+'), ('k|leg1', 'c1+'), ('T1|T2', 'hard')):
        g = Graph(*name.split('|'))
        for gname, gauge in (('Feynman', None), ('axial', P.AXIAL_N)):
            row = {}
            for tag, kind, o in [('gluon', None, 1)] + variants(gauge):
                best = {}
                for cp, cm, ct in P.routings('dps', lmode):
                    if kind is None:
                        out = P.region(g, 'dps', lmode, cp, cm, co, gauge=gauge, cperp=ct, force=True)
                    else:
                        out = P.region(g, 'dps', lmode, cp, cm, co, gauge=gauge, cperp=ct, force=True,
                                       num=numerator_function(kind, o), gluons=outer_gluons(g))
                    if 'P' not in out:
                        continue
                    _, surf = P.surface(g, 'dps', lmode, cp, cm, co, cperp=ct)
                    if not surf['pinch']:
                        continue
                    for nu, p in out['P'].items():
                        if p is not None and (nu not in best or p < best[nu]):
                            best[nu] = p
                row[tag] = {k: str(v) for k, v in best.items()}
            print(f'   {name:8s} {lmode:5s} {gname:8s} {row}')
