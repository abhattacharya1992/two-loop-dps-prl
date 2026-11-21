#!/usr/bin/env python3
"""Coverage: every pinch surface of DPS type on which a soft line touches an effective vertex.

All labellings of the 54 graphs of graphs.py that pass the one-vertex condition are decided by the
linear programmes (labellings.labellings, power.classify) and saturated (labellings.saturate), as in
item 1. On every saturated labelling of DPS type, the lines labelled S (zero momentum at
lambda = 0) with an end at the effective vertex H1 or H2 are listed. Each such surface is matched,
by an isomorphism of labelled graphs, to one diagram of diagrams.Diagram (the soft gluon from 'src'
to 'dst') whose region (box at the DPS scaling, soft gluon of soft type) has exactly that labelling at
lambda = 0: the external legs p1, p2, p3, p4 are fixed, the other vertices are permuted, edges are
compared as undirected lines together with their labels (a collinear label changes sign with the
orientation). A surface without a match makes the program fail.

    python3 coverage.py [OUTPUT.json] [NPROC]
"""
import itertools
import random
import sys
from collections import Counter
from fractions import Fraction as F
from multiprocessing import Pool

import common2
import diagrams as DG
import power as P
import graphs as G
import labellings as L
import rules as RU

EFFECTIVE = {'H1', 'T1', 'H2', 'T2'}


def candidate_pairs():
    sites = list(DG.SUB1 + DG.SUB2 + DG.SPLIT1 + DG.SPLIT2)
    out = []
    for src in sites:
        for dst in DG.SUB1 + DG.SUB2:
            if src == dst:
                continue
            if not ({src, dst} & EFFECTIVE):
                continue
            try:
                DG.Diagram(src, dst)
            except ValueError:
                continue
            out.append((src, dst))
    return out


def label_at_zero(vec):
    """label of a Poly 4-vector (Cartesian) at u = 0"""
    v = [c.value(0, 0) for c in vec]
    a, c = (v[0] + v[3]) / 2, (v[0] - v[3]) / 2               # plus, minus (sud convention)
    perp = (v[1], v[2])
    if a == 0 and c == 0 and perp == (0, 0):
        return 'S'
    if c == 0 and perp == (0, 0):
        return '1+' if a > 0 else '1-'
    if a == 0 and perp == (0, 0):
        return '2+' if c > 0 else '2-'
    return 'H'


def my_graph(diagram):
    co = P.coefficients(random.Random(1000))
    vecs, _ = DG.region_vectors(diagram, 'soft', co)
    ends = {}
    marks = {}
    for i, (kind, slots, info) in enumerate(diagram.vertices):
        name = f'v{i}'
        for lab, end in slots:
            if end == 'ext':
                marks[name] = lab                                  # P1 or P2
            else:
                ends.setdefault(lab, {})[end] = name
        if kind in ('eff2', 'eff3', 'EIK', 'RT'):
            labs = {lab for lab, _ in slots}
            marks[name] = 'H1' if labs & {'kup', 'kdn', 'tip1', 'rup', 'rdn'} else 'H2'
    edges = []
    for lab, e in ends.items():
        edges.append((lab, e['t'], e['h'], label_at_zero(vecs[lab])))
    vertices = [f'v{i}' for i in range(len(diagram.vertices))]
    return vertices, marks, edges


def their_graph(g, sat):
    marks = {}
    for v, items in g.ext.items():
        for sym, _ in items:
            marks[v] = {'p1': 'P1', 'p2': 'P2', 'Q1': 'H1', 'Q2': 'H2'}[sym]
    edges = [(name, t, h, sat[name]) for name, t, h, _ in g.edges]
    return list(g.vertices), marks, edges


def flip(lab):
    return lab if lab in ('H', 'S') else lab[0] + ('-' if lab[1] == '+' else '+')


def isomorphic(A, B):
    (va, ma, ea), (vb, mb, eb) = A, B
    if len(va) != len(vb) or len(ea) != len(eb) or sorted(ma.values()) != sorted(mb.values()):
        return None
    inv_b = {m: v for v, m in mb.items()}
    fixed = {v: inv_b[m] for v, m in ma.items()}
    free_a = [v for v in va if v not in ma]
    free_b = [v for v in vb if v not in mb]
    if len(free_a) != len(free_b):
        return None
    eb_key = Counter()
    for _, t, h, lab in eb:
        eb_key[(t, h, lab)] += 1
    for perm in itertools.permutations(free_b):
        mp = dict(fixed)
        mp.update(zip(free_a, perm))
        cnt = Counter()
        ok = True
        for _, t, h, lab in ea:
            T, Hh = mp[t], mp[h]
            if eb_key[(T, Hh, lab)] - cnt[(T, Hh, lab)] > 0:
                cnt[(T, Hh, lab)] += 1
            elif eb_key[(Hh, T, flip(lab))] - cnt[(Hh, T, flip(lab))] > 0:
                cnt[(Hh, T, flip(lab))] += 1
            else:
                ok = False
                break
        if ok:
            return mp
    return None


def surfaces_with_soft_at_effective_vertex(name):
    g = G.Graph(*name.split('|'))
    out = []
    for lab in L.labellings(g):
        res = P.classify(g, lab)
        if not res['pinch'] or res['kind'] != 'DPS':
            continue
        for sat in L.saturate(g, lab):
            touch = sorted({(e[0], v) for e in g.edges if sat[e[0]] == 'S' for v in (e[1], e[2]) if v in ('H1', 'H2')})
            if touch:
                out.append((tuple(sorted(sat.items())), tuple(touch)))
    return name, sorted(set(out))


def main(out_path=None, nproc=2):
    names = [g.name for g in G.all_graphs()]
    if len(names) != 54:
        raise ArithmeticError('not the list of 54 graphs')
    with Pool(nproc) as pool:
        parts = pool.map(surfaces_with_soft_at_effective_vertex, names, chunksize=1)
    pairs = candidate_pairs()
    mine = {pr: my_graph(DG.Diagram(*pr)) for pr in pairs}
    rows = []
    for name, items in parts:
        g = G.Graph(*name.split('|'))
        for sat, touch in items:
            satd = dict(sat)
            theirs = their_graph(g, satd)
            match = [pr for pr in pairs if isomorphic(mine[pr], theirs) is not None]
            if not match:
                raise ArithmeticError(f'{name} {satd}: no diagram of the class matches')
            rows.append({'graph': name, 'labels': satd, 'soft line at the effective vertex': [list(t) for t in touch],
                         'diagram (src->dst)': [f'{a}->{b}' for a, b in match]})
    classes = Counter()
    for r in rows:
        for m in r['diagram (src->dst)']:
            classes[m] += 1
    out = {'what': 'DPS-type pinch surfaces of the 54 graphs with a soft line at an effective vertex, matched to diagrams.Diagram',
           'graphs': names, 'surfaces': len(rows), 'graphs with such surfaces': sorted({r['graph'] for r in rows}),
           'diagram classes used': dict(classes), 'rows': rows, 'failures': []}
    if out_path:
        print('sha256', common2.write_json(out_path, out))
    print(len(rows), 'surfaces in', len(out['graphs with such surfaces']), 'graphs; every one matched')
    for k, v in sorted(classes.items()):
        print(f'   {k}: {v}')
    return out


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else None, int(sys.argv[2]) if len(sys.argv) > 2 else 2)
