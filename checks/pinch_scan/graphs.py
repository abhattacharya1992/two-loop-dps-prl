#!/usr/bin/env python3
"""Two-loop graphs that contain the DPS box: the box plus one line.

The box (Letter, Fig. 1(b)) has the vertices a1 (p1 enters), a2 (p2 enters), H1 (S1 leaves with Q1)
and H2 (S2 leaves with Q2) and the lines

    k: a1 -> H1,   kb: a1 -> H2,   r: a2 -> H1,   rb: a2 -> H2.

The reduced diagram of a DPS-type pinch surface with one loop is the box, so a two-loop graph with
such a surface is the box with one more line 'ell' between two sites, the vertices H1 and H2 of
the box being single vertices or, for the tip sites below, a three- or four-gluon vertex joined to
the effective vertex by one off-shell line. A site is one of the four lines (a new three-point
vertex on it), one of the two incoming legs (a new three-point vertex on the leg, which creates the
internal line leg1_in or leg2_in between it and a1 or a2), one of the four vertices (which then
has one more line), or a tip T1, T2: the lines k and r then meet at a QCD vertex C1, a line tip1
joins C1 to the effective vertex H1, and the new line ends at H1 (the site H1 then means C1).
Both ends on the same leg (a correction to an external leg) and both ends on the same vertex (a
tadpole) are left out, as are graphs in which one coloured line carries all the momentum of S1 or
S2. With a tip, only the five graphs T1|H1, T2|H2, T1|T2, T1|H2, H1|T2 are new: a tip with any other
site is a graph already in the list under another name (census_check.py compares the list with
the independent inventory of the earlier repository: 41 + 5 distinct topologies).

Momenta: K is the momentum of the last segment of the line k (the one that enters H1) and L that of
the new line, from its first site to its second; every other line follows from momentum
conservation as an integer combination of K, L, p1, p2 and Q1 (Q2 = p1 + p2 - Q1).

Other loop momenta: Graph(A, B, basis=(line1, sign1, line2, sign2)) takes K = sign1 times the
momentum of line1 and L = sign2 times that of line2. The graph is the same; its name gets the
suffix @line1:sign1:line2:sign2. This is used for the pinch surfaces on which the line 'ell' is
collinear and one of the box lines is soft (labellings.py): with K on the collinear line that
enters the hard vertex of S1 and L on the soft line, they are reached by the same scalings as the
surfaces with a soft line 'ell'.
"""
from collections import defaultdict

LINES = {'k': ('a1', 'H1'), 'kb': ('a1', 'H2'), 'r': ('a2', 'H1'), 'rb': ('a2', 'H2')}
SITES = ['k', 'kb', 'r', 'rb', 'leg1', 'leg2', 'a1', 'a2', 'H1', 'H2']
SYMBOLS = ('K', 'L', 'p1', 'p2', 'Q1')
JET1_SITES = ['leg1', 'k', 'kb', 'a1']
JET2_SITES = ['leg2', 'r', 'rb', 'a2']


class Graph:
    def __init__(self, A, B, basis=None):
        if A == B and A not in LINES:
            raise ValueError('both ends on the same leg or vertex')
        self.basis = basis
        self.name = f'{A}|{B}' + ('' if basis is None else '@' + ':'.join(str(b) for b in basis))
        self.sites = (A, B)
        cuts = defaultdict(list)
        legcut = {}
        ends = []
        tips = {s for s in (A, B) if s in ('T1', 'T2')}
        corner = {'H1': 'C1' if 'T1' in tips else 'H1', 'H2': 'C2' if 'T2' in tips else 'H2'}
        for idx, site in enumerate((A, B)):
            if site in ('T1', 'T2'):
                ends.append('H' + site[1])
            elif site in ('H1', 'H2'):
                ends.append(corner[site])
            elif site in LINES:
                v = f'u{idx}'
                cuts[site].append(v)
                ends.append(v)
            elif site in ('leg1', 'leg2'):
                v = f'u{idx}'
                legcut[site] = v
                ends.append(v)
            else:
                ends.append(site)
        self.edges = []                                  # (name, tail, head, parent line)
        for name, (t, h) in LINES.items():
            chain = [t] + cuts[name] + [corner[h]]
            for i in range(len(chain) - 1):
                seg = name if len(chain) == 2 else f'{name}_{i + 1}'
                self.edges.append((seg, chain[i], chain[i + 1], name))
        self.ext = defaultdict(list)                     # vertex -> [(momentum symbol, +1 in / -1 out)]
        for leg, vertex, sym in (('leg1', 'a1', 'p1'), ('leg2', 'a2', 'p2')):
            if leg in legcut:
                self.edges.append((leg + '_in', legcut[leg], vertex, leg))
                self.ext[legcut[leg]].append((sym, 1))
            else:
                self.ext[vertex].append((sym, 1))
        for tip in sorted(tips):
            self.edges.append(('tip' + tip[1], 'C' + tip[1], 'H' + tip[1], 'tip' + tip[1]))
        self.ext['H1'].append(('Q1', -1))
        self.ext['H2'].append(('Q2', -1))
        self.edges.append(('ell', ends[0], ends[1], 'ell'))
        self.vertices = sorted({v for e in self.edges for v in e[1:3]})
        self.gluon_leg = {v: sym for v, items in self.ext.items() for sym, s in items if sym in ('p1', 'p2')}
        self.kchord = [e[0] for e in self.edges if e[3] == 'k' and e[2] in ('H1', 'C1')][0]
        self.mom = self._route()
        self.vtype = {}
        for v in self.vertices:
            n = sum(1 for e in self.edges if e[1] == v) + sum(1 for e in self.edges if e[2] == v)
            if v in ('H1', 'H2'):
                self.vtype[v] = f'H{n}'
            else:
                self.vtype[v] = f'g{n + (1 if v in self.gluon_leg else 0)}'
        if any(t not in ('g3', 'g4', 'H2', 'H3') for t in self.vtype.values()):
            raise ValueError(f'vertex types {self.vtype}')

    def _route(self):
        if self.basis is None:
            mom = {self.kchord: {'K': 1}, 'ell': {'L': 1}}
        else:
            l1, s1, l2, s2 = self.basis
            if l1 == l2 or not {l1, l2} <= {e[0] for e in self.edges} or abs(s1) != 1 or abs(s2) != 1:
                raise ValueError(f'basis {self.basis}')
            mom = {l1: {'K': s1}, l2: {'L': s2}}
        unknown = {e[0] for e in self.edges} - set(mom)
        while unknown:
            progress = False
            for v in self.vertices:
                inc = [e for e in self.edges if v in e[1:3] and e[1] != e[2]]
                open_ = [e for e in inc if e[0] in unknown]
                if len(open_) != 1:
                    continue
                total = defaultdict(int)                 # net momentum flowing into v from known sources
                for sym, s in self.ext[v]:
                    if sym == 'Q2':
                        for q, c in (('p1', 1), ('p2', 1), ('Q1', -1)):
                            total[q] += s * c
                    else:
                        total[sym] += s
                for e in inc:
                    if e[0] in unknown:
                        continue
                    sign = 1 if e[2] == v else -1
                    for q, c in mom[e[0]].items():
                        total[q] += sign * c
                e = open_[0]
                sign = -1 if e[2] == v else 1            # the unknown line carries the surplus out of v
                mom[e[0]] = {q: sign * c for q, c in total.items() if c}
                unknown.discard(e[0])
                progress = True
            if not progress:
                raise ArithmeticError('momentum routing failed')
        # conservation at every vertex, as a check of the routing
        for v in self.vertices:
            total = defaultdict(int)
            for sym, s in self.ext[v]:
                if sym == 'Q2':
                    for q, c in (('p1', 1), ('p2', 1), ('Q1', -1)):
                        total[q] += s * c
                else:
                    total[sym] += s
            for e in self.edges:
                if e[1] == e[2]:
                    continue
                if e[2] == v:
                    for q, c in mom[e[0]].items():
                        total[q] += c
                if e[1] == v:
                    for q, c in mom[e[0]].items():
                        total[q] -= c
            if any(total.values()):
                raise ArithmeticError(f'momentum not conserved at {v}')
        return mom

    def coefficient(self, edge, symbol):
        return self.mom[edge].get(symbol, 0)


def from_name(name):
    """Graph from its name, with or without the suffix of a basis"""
    base, _, tail = name.partition('@')
    basis = None
    if tail:
        l1, s1, l2, s2 = tail.split(':')
        basis = (l1, int(s1), l2, int(s2))
    return Graph(*base.split('|'), basis=basis)


def all_graphs():
    out = []
    for i, A in enumerate(SITES):
        for B in SITES[i:]:
            if A == B and A not in LINES:
                continue
            out.append(Graph(A, B))
    for A, B in TIP_GRAPHS:
        out.append(Graph(A, B))
    return out


TIP_GRAPHS = [('T1', 'H1'), ('T2', 'H2'), ('T1', 'T2'), ('T1', 'H2'), ('H1', 'T2')]


if __name__ == '__main__':
    gs = all_graphs()
    print(len(gs), 'graphs')
    for g in gs[:6] + [Graph('leg1', 'leg2'), Graph('k', 'H1'), Graph('leg1', 'a1')]:
        print(g.name, g.vtype)
        for e in g.edges:
            print('   ', e[0], e[1], '->', e[2], g.mom[e[0]])
