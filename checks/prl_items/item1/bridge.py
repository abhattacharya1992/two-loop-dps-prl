#!/usr/bin/env python3
"""Graph part of the item-1 check: hard bridges, the routing of p3 through hard lines, cut flux.

A labelling assigns to every line of a graph of graphs.py one of H (hard: generic momentum,
virtuality of order s at lambda = 0), 1+, 1-, 2+, 2- (collinear to p1 or p2) or S (zero momentum).
The momentum of a line is an integer combination of K, L, p1, p2, Q1 (Q1 = p3, Q2 = p4 = p1 + p2 - p3),
stored in graph.mom. Q1 leaves the graph at H1 and Q2 at H2, so the Q1 component flows in at H2
and out at H1.

  bridge(graph, label)       H1 and H2 lie in one connected component of the hard lines.
  hard_path(graph, label)    a path of hard lines from H2 to H1 (breadth-first, deterministic).
  routing_on_path(path)      the Q1 coefficients c_e: +1 or -1 on the lines of the path (sign of
                             the stored direction relative to the flow H2 -> H1), 0 elsewhere.
  conserved(graph, c)        c is a particular solution of momentum conservation for Q1.
  reroute(graph, c)          integers (alpha, beta) with a_e - c_e = alpha K_e + beta L_e for every
                             line e (a_e, K_e, L_e: coefficients of Q1, K, L in graph.mom), i.e. the
                             shift K = K' - alpha Q1, L = L' - beta Q1 turns graph.mom into the
                             routing c; verified line by line.
  cut_flux(graph, label, c)  for a labelling without bridge: the lines with one end in the hard
                             component of H1 (all non-hard) and the net Q1 coefficient that they
                             carry into it; momentum conservation requires +1 for every routing.
"""
from collections import defaultdict, deque
from fractions import Fraction as F


class NoHardPath(ArithmeticError):
    """raised when p3 cannot be routed through hard lines: H1 and H2 are not hard-connected"""


class RoutingError(ArithmeticError):
    pass


def components(graph, label):
    parent = {v: v for v in graph.vertices}

    def find(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v
    for name, t, h, _ in graph.edges:
        if label[name] == 'H':
            parent[find(t)] = find(h)
    return {v: find(v) for v in graph.vertices}


def bridge(graph, label):
    comp = components(graph, label)
    return comp['H1'] == comp['H2']


def hard_path(graph, label):
    """[(line, +1 if traversed from tail to head else -1)] from H2 to H1 through hard lines"""
    adj = defaultdict(list)
    for name, t, h, _ in graph.edges:
        if label[name] == 'H' and t != h:
            adj[t].append((h, name, 1))
            adj[h].append((t, name, -1))
    for v in adj:
        adj[v].sort()
    prev = {'H2': None}
    queue = deque(['H2'])
    while queue:
        v = queue.popleft()
        if v == 'H1':
            break
        for w, name, sgn in adj[v]:
            if w not in prev:
                prev[w] = (v, name, sgn)
                queue.append(w)
    if 'H1' not in prev:
        raise NoHardPath('no path of hard lines from H2 to H1')
    path = []
    v = 'H1'
    while prev[v] is not None:
        u, name, sgn = prev[v]
        path.append((name, sgn))
        v = u
    return path[::-1]


def routing_on_path(graph, path):
    c = {e[0]: 0 for e in graph.edges}
    for name, sgn in path:
        if c[name]:
            raise RoutingError('a line used twice by the path')
        c[name] = sgn
    return c


def external_q1(graph, v):
    """Q1 coefficient of the external momentum flowing into v"""
    out = 0
    for sym, sgn in graph.ext[v]:
        if sym == 'Q1':
            out += sgn                       # Q1 leaves: sgn = -1
        elif sym == 'Q2':
            out += -sgn                      # Q2 = p1 + p2 - Q1 leaves: +1
    return out


def conserved(graph, c):
    for v in graph.vertices:
        total = external_q1(graph, v)
        for name, t, h, _ in graph.edges:
            if t == h:
                continue
            if h == v:
                total += c[name]
            if t == v:
                total -= c[name]
        if total != 0:
            return False
    return True


def coefficient_vectors(graph):
    a = {e[0]: graph.coefficient(e[0], 'Q1') for e in graph.edges}
    kv = {e[0]: graph.coefficient(e[0], 'K') for e in graph.edges}
    lv = {e[0]: graph.coefficient(e[0], 'L') for e in graph.edges}
    return a, kv, lv


def reroute(graph, c):
    """(alpha, beta), integers, with a - c = alpha K + beta L on every line; raises otherwise"""
    if not conserved(graph, c):
        raise RoutingError('the new routing violates momentum conservation')
    a, kv, lv = coefficient_vectors(graph)
    names = [e[0] for e in graph.edges]
    d = {n: a[n] - c[n] for n in names}
    sol = None
    for i in range(len(names)):                          # a nonsingular 2x2 minor of (K_e, L_e)
        for j in range(i + 1, len(names)):
            m11, m12, m21, m22 = kv[names[i]], lv[names[i]], kv[names[j]], lv[names[j]]
            det = m11 * m22 - m12 * m21
            if det:
                alpha = F(d[names[i]] * m22 - m12 * d[names[j]], det)
                beta = F(m11 * d[names[j]] - d[names[i]] * m21, det)
                sol = (alpha, beta)
                break
        if sol:
            break
    if sol is None:
        raise RoutingError('K and L are not independent loop momenta')
    alpha, beta = sol
    for n in names:
        if d[n] != alpha * kv[n] + beta * lv[n]:
            raise RoutingError(f'the difference of the routings is not a combination of the loops on line {n}')
    if alpha.denominator != 1 or beta.denominator != 1:
        raise RoutingError('non-integral shift')
    return int(alpha), int(beta)


def rerouted_mom(graph, c, alpha, beta):
    """graph.mom in the variables K' = K + alpha Q1, L' = L + beta Q1 (symbols 'K', 'L' now mean
    K', L'); verified against the substitution K = K' - alpha Q1, L = L' - beta Q1"""
    out = {}
    for name, _, _, _ in graph.edges:
        old = graph.mom[name]
        sub = defaultdict(int)
        for sym, coef in old.items():
            if sym == 'K':
                sub['K'] += coef
                sub['Q1'] += -alpha * coef
            elif sym == 'L':
                sub['L'] += coef
                sub['Q1'] += -beta * coef
            else:
                sub[sym] += coef
        sub = {k: v for k, v in sub.items() if v}
        new = {k: v for k, v in old.items() if k != 'Q1'}
        if c[name]:
            new['Q1'] = c[name]
        if sub != new:
            raise RoutingError(f'line {name}: substitution gives {sub}, routing gives {new}')
        out[name] = new
    return out


def route_through_hard_lines(graph, label):
    """the full construction for a labelling with bridge; returns a record. Raises NoHardPath if
    there is no bridge (negative control) and RoutingError on any inconsistency."""
    path = hard_path(graph, label)
    c = routing_on_path(graph, path)
    for name, sgn in path:
        if label[name] != 'H':
            raise RoutingError(f'path uses the non-hard line {name}')
    alpha, beta = reroute(graph, c)
    mom = rerouted_mom(graph, c, alpha, beta)
    nonhard_q = [n for n in mom if label[n] != 'H' and mom[n].get('Q1', 0)]
    if nonhard_q:
        raise RoutingError(f'non-hard lines carry p3: {nonhard_q}')
    return {'path': [f'{n}:{s:+d}' for n, s in path], 'alpha': alpha, 'beta': beta, 'c': c, 'mom': mom}


def cut_flux(graph, label, c=None):
    """lines leaving the hard component of H1 and the net Q1 coefficient they carry into it"""
    comp = components(graph, label)
    if comp['H1'] == comp['H2']:
        raise RoutingError('cut_flux needs a labelling without bridge')
    inside = {v for v in graph.vertices if comp[v] == comp['H1']}
    if c is None:
        c = coefficient_vectors(graph)[0]
    cut, flux = [], 0
    for name, t, h, _ in graph.edges:
        if (t in inside) == (h in inside):
            continue
        if label[name] == 'H':
            raise RoutingError('a hard line leaves the hard component')
        cut.append(name)
        flux += c[name] if h in inside else -c[name]
    ext = sum(external_q1(graph, v) for v in inside)
    return {'cut': sorted(cut), 'flux': flux, 'external': ext,
            'carrying p3': sorted(n for n in cut if c[n])}


def shifted(graph, alpha, beta):
    """the routing of Q1 after K -> K + alpha Q1, L -> L + beta Q1"""
    a, kv, lv = coefficient_vectors(graph)
    return {n: a[n] - alpha * kv[n] - beta * lv[n] for n in a}
