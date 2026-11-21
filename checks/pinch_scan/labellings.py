#!/usr/bin/env python3
"""Every labelling of every graph: all pinch surfaces at p_T = 0, graph by graph (note, Sec. 7).

For each graph of graphs.py every line is labelled

    H        contracted (Feynman parameter zero; its momentum is not restricted),
    1+ 1-    on shell and collinear to p1, along or against the direction in which the line is stored,
    2+ 2-    the same for p2,
    S        zero momentum,

which by Lemma T of the note exhausts the solutions of the Landau equations at p_T = 0. Each
labelling is reduced (H lines contracted, S lines deleted) and decided by the linear programmes of
reduced.py and, independently, by the predicate of the general argument; power.classify raises if
the two disagree. Labellings that violate momentum conservation at a single vertex are discarded
before that (a vertex without an H line needs lines of each collinear type on both sides or on
neither); this is the one-vertex certificate of reduced.py and loses no pinch.

Second step, surfaces in momentum space. A contracted line has no condition on its momentum, but
momentum conservation can force it on shell (a contracted line that carries all the momentum of one
collinear line, say). The surface of a labelling is therefore described by its saturated form:
the labels that the lines have at a generic point of the surface (found by exact linear algebra:
the conditions of the labelling are linear in the eight light-cone and transverse components of the
two loop momenta). Two labellings with the same saturated form, on the same graph or on isomorphic
graphs, are the same pinch surface.

Third step, coverage. The limit lambda -> 0 of every region scanned by run_power.py is a labelling
by momenta. Every pinch surface must be the limit of at least one scanned region, otherwise its
power counting is missing; and a scanned region lies on a pinch surface if and only if its limit is
one of the saturated forms.

    python3 labellings.py [OUTPUT.json]
"""
import itertools
import json
import random
import sys
import time
from collections import Counter, defaultdict
from multiprocessing import Pool

from fractions import Fraction as F

import lp_exact as lp
import power as P
from graphs import Graph, all_graphs, from_name

LABELS = ('H', '1+', '1-', '2+', '2-', 'S')


def vertex_ok(graph, v, label):
    """necessary condition at a vertex all of whose lines are labelled and none is contracted"""
    inc = [(name, t, h) for name, t, h, _ in graph.edges if v in (t, h)]
    if any(label[name] == 'H' for name, _, _ in inc):
        return True
    for typ, sym in (('1', 'p1'), ('2', 'p2')):
        into = out = 0
        for name, t, h in inc:
            lab = label[name]
            if lab[0] != typ:
                continue
            forward = lab[1] == '+'
            if (h == v) == forward:
                into += 1
            else:
                out += 1
        for s, _ in graph.ext[v]:
            if s == sym:
                into += 1
            elif s in ('Q1', 'Q2'):
                out += 1
        if (into > 0) != (out > 0):
            return False
    return True


def labellings(graph):
    """all labellings that pass the one-vertex condition"""
    names = [e[0] for e in graph.edges]
    last = {}                                            # vertex -> index of its last line
    for i, (name, t, h, _) in enumerate(graph.edges):
        last[t] = i
        last[h] = i
    closing = defaultdict(list)
    for v, i in last.items():
        closing[i].append(v)
    label = {}

    def rec(i):
        if i == len(names):
            yield dict(label)
            return
        for lab in LABELS:
            label[names[i]] = lab
            if all(vertex_ok(graph, v, label) for v in closing[i]):
                yield from rec(i + 1)
        del label[names[i]]
    yield from rec(0)


def canonical(graph, label):
    """the labelled graph up to the names of the vertices without an external leg"""
    fixed = {}
    for v in graph.vertices:
        tags = sorted(s for s, _ in graph.ext[v])
        if tags:
            fixed[v] = '{' + ','.join(tags) + '}'
    free = [v for v in graph.vertices if v not in fixed]
    best = None
    for perm in itertools.permutations(range(len(free))):
        name = dict(fixed)
        name.update({v: f'v{i}' for v, i in zip(free, perm)})
        items = []
        for e, t, h, _ in graph.edges:
            lab = label[e]
            a, b = name[t], name[h]
            if lab in ('H', 'S'):
                items.append((lab,) + tuple(sorted((a, b))))
            elif lab[1] == '+':
                items.append((lab[0], a, b))
            else:
                items.append((lab[0], b, a))
        s = ';'.join(' '.join(i) for i in sorted(items))
        if best is None or s < best:
            best = s
    return best


def _solve_affine(rows, rhs, n):
    """particular solution and null space of rows.x = rhs (exact); None if inconsistent"""
    M = [list(map(F, r)) + [F(b)] for r, b in zip(rows, rhs)]
    pivots, r = [], 0
    for c in range(n):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [v / pv for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        pivots.append(c)
        r += 1
    if any(all(v == 0 for v in row[:n]) and row[n] != 0 for row in M):
        return None
    x0 = [F(0)] * n
    for i, c in enumerate(pivots):
        x0[c] = M[i][n]
    null = []
    for fcol in (c for c in range(n) if c not in pivots):
        u = [F(0)] * n
        u[fcol] = F(1)
        for i, c in enumerate(pivots):
            u[c] = -M[i][fcol]
        null.append(u)
    return x0, null


def line_forms(graph, x=P.X0, y=P.Y0):
    """momentum of every line at q_perp = 0: for each of its four components (plus, minus, two
    transverse) the coefficients of the eight components of K and L, and the constant"""
    out = {}
    for name, _, _, _ in graph.edges:
        m = graph.mom[name]
        cK, cL, c1, c2, cQ = (m.get(s, 0) for s in ('K', 'L', 'p1', 'p2', 'Q1'))
        const = (c1 + cQ * x, c2 + cQ * y, F(0), F(0))
        comps = []
        for c in range(4):
            row = [0] * 8
            row[c], row[4 + c] = cK, cL
            comps.append((row, const[c]))
        out[name] = comps
    return out


def label_of(vec):
    if all(c == 0 for c in vec):
        return 'S'
    if vec[1] == 0 and vec[2] == 0 and vec[3] == 0:
        return '1+' if vec[0] > 0 else '1-'
    if vec[0] == 0 and vec[2] == 0 and vec[3] == 0:
        return '2+' if vec[1] > 0 else '2-'
    return 'H'


def _interior(x0, null, ineq, seed):
    """a generic point of {x0 + null.c} with s (row.x + const) > 0 for all (s, row, const); None if empty"""
    d = len(null)
    g = [[s * sum(F(a) * u[j] for j, a in enumerate(row)) for u in null] for s, row, _ in ineq]
    h = [s * (sum(F(a) * x0[j] for j, a in enumerate(row)) + const) for s, row, const in ineq]
    A_ub, b_ub = [], []
    for gi, hi in zip(g, h):                             # maximise t with g.c + h >= t, |c_j| <= 5, t <= 1
        A_ub.append([-v for v in gi] + [F(1)])
        b_ub.append(hi)
    for j in range(d):
        for sgn in (1, -1):
            row = [F(0)] * (d + 1)
            row[j] = F(sgn)
            A_ub.append(row)
            b_ub.append(F(5))
    A_ub.append([F(0)] * d + [F(1)])
    b_ub.append(F(1))
    out = lp.solve_checked([F(0)] * d + [F(1)], [], [], A_ub, b_ub)
    if out['status'] != 'optimal' or out['value'] <= 0:
        return None
    c0, t = out['u'][:d], out['value']
    rng = random.Random(seed)
    r = [F(rng.randint(-997, 997), 1009) for _ in range(d)]
    worst = max([abs(sum(a * b for a, b in zip(gi, r))) for gi in g] or [F(0)])
    delta = t / (2 * (1 + worst))
    c = [a + delta * b for a, b in zip(c0, r)]
    return [x0[j] + sum(c[i] * null[i][j] for i in range(d)) for j in range(8)]


def saturate(graph, label, x=P.X0, y=P.Y0):
    """the labels of all lines at generic points of the surface of the labelling. A contracted line
    that is forced to be collinear can carry either sign of the fraction; each possible assignment
    of these signs is one chamber of the surface and gives one saturated labelling. Returns the
    list of saturated labellings (empty if the surface is empty)."""
    forms = line_forms(graph, x, y)
    rows, rhs, ineq = [], [], []
    for name, lab in label.items():
        comps = forms[name]
        if lab == 'H':
            continue
        zero = {'S': (0, 1, 2, 3), '1': (1, 2, 3), '2': (0, 2, 3)}[lab[0]]
        for c in zero:
            rows.append(comps[c][0])
            rhs.append(-comps[c][1])
        if lab != 'S':
            c = 0 if lab[0] == '1' else 1
            ineq.append((1 if lab[1] == '+' else -1, comps[c][0], comps[c][1]))
    sol = _solve_affine(rows, rhs, 8)
    if sol is None:
        return []
    x0, null = sol

    def labels_at(point):
        sat = {}
        for name, comps in forms.items():
            vec = [sum(F(a) * point[j] for j, a in enumerate(row)) + const for row, const in comps]
            sat[name] = label_of(vec)
            if label[name] != 'H' and sat[name] != label[name]:
                raise ArithmeticError('a generic point of the surface does not have the labels of the labelling')
        return sat

    point = _interior(x0, null, ineq, 1)
    if point is None:
        return []
    first = labels_at(point)
    forced = [name for name in label if label[name] == 'H' and first[name] in ('1+', '1-', '2+', '2-')]
    out = []
    for signs in itertools.product((1, -1), repeat=len(forced)):
        extra = []
        for name, sgn in zip(forced, signs):
            c = 0 if first[name][0] == '1' else 1
            extra.append((sgn, forms[name][c][0], forms[name][c][1]))
        labels = []
        for seed in (1, 2):
            point = _interior(x0, null, ineq + extra, seed)
            if point is None:
                break
            labels.append(labels_at(point))
        if not labels:
            continue
        if labels[0] != labels[1]:
            raise ArithmeticError('two generic points of one chamber with different labels')
        for name, sgn in zip(forced, signs):
            if labels[0][name] != first[name][0] + ('+' if sgn > 0 else '-'):
                raise ArithmeticError('sign of a forced line')
        out.append(labels[0])
    if not out:
        raise ArithmeticError('a non-empty surface without a chamber')
    return out


def second_loop(graph, label, res):
    """where the second loop of a two-loop graph is on this surface"""
    nsoft = len(res['soft'])
    loops = [b for b in res['blobs'] if b['loops'] >= 1]
    if nsoft == 0 and not loops:
        return 'second loop collinear'
    if nsoft and not loops:
        return f'{nsoft} soft line' + ('s' if nsoft > 1 else '')
    if loops and not nsoft:
        return '; '.join(f"{b['loops']}-loop hard subgraph, {','.join(b['legs']) or 'no leg'}: {b['scale']}" for b in loops)
    return 'soft line and hard loop'


def soft_line_basis(graph, sat):
    """for a DPS-type surface with one soft line: K on the collinear line that enters the hard
    subgraph of S1 from the first jet (it carries the fraction x), L on the soft line"""
    parent = {v: v for v in graph.vertices}

    def find(v):
        while parent[v] != v:
            v = parent[v]
        return v
    for name, t, h, _ in graph.edges:
        if sat[name] == 'H':
            parent[find(t)] = find(h)
    target = find('H1')
    kline = []
    for name, t, h, _ in graph.edges:
        if sat[name][0] != '1':
            continue
        tail, head = (t, h) if sat[name][1] == '+' else (h, t)
        if find(head) == target and find(tail) != target:
            kline.append((name, 1 if sat[name][1] == '+' else -1))
    soft = [name for name in sat if sat[name] == 'S']
    if len(kline) != 1 or len(soft) != 1:
        return None
    return (kline[0][0], kline[0][1], soft[0], 1)


def reach_with_basis(name):
    """limits of the regions K = dps, L soft-type of a graph with another choice of loop momenta"""
    g = from_name(name)
    out = set()
    for draw in (0, 1):
        co = P.coefficients(random.Random(1000 + draw))
        for lmode in P.SOFT_TYPE:
            for cp, cm, ct in P.routings('dps', lmode):
                lab, res = P.surface(g, 'dps', lmode, cp, cm, co, cperp=ct)
                out.add(canonical(g, lab))
    return out


def work(name):
    g = Graph(*name.split('|'))
    n = 0
    found = []
    for label in labellings(g):
        n += 1
        res = P.classify(g, label)                       # LP and predicate; raises if they disagree
        if res['pinch']:
            chambers = saturate(g, label)
            if not chambers:
                raise ArithmeticError('a pinch labelling without a point')
            for sat in chambers:
                sres = P.classify(g, sat)
                found.append({'lines': label, 'kind': res['kind'], 'signature': res['signature'],
                              'second loop': second_loop(g, label, res), 'canonical': canonical(g, sat),
                              'saturated': sat, 'saturated is a pinch with all its lines': sres['pinch'],
                              'blobs': res['blobs'], 'soft': res['soft'], 'hard': res['hard']})
    # limits of the scanned regions of this graph
    reached = {}
    for draw in (0, 1):
        co = P.coefficients(random.Random(1000 + draw))
        for kmode in P.K_MODES:
            for lmode in P.L_MODES:
                for cp, cm, ct in P.routings(kmode, lmode):
                    lab, res = P.surface(g, kmode, lmode, cp, cm, co, cperp=ct)
                    c = canonical(g, lab)
                    reached[c] = reached.get(c, False) or res['pinch']
    return {'graph': name, 'lines': len(g.edges), 'labellings': 6 ** len(g.edges), 'tested': n, 'pinches': found,
            'reached': reached}


def main(out_path=None):
    t0 = time.time()
    names = [g.name for g in all_graphs()]
    with Pool(2) as pool:
        parts = pool.map(work, names, chunksize=1)
    reached = {}
    for p in parts:
        for c, flag in p['reached'].items():
            reached[c] = reached.get(c, False) or flag
    surfaces = {}
    for p in parts:
        for f in p['pinches']:
            s = surfaces.setdefault(f['canonical'], {'kinds': set(), 'second loop': set(), 'graphs': set(),
                                                     'example': f['saturated'], 'examples': {}, 'labellings': 0, 'own': False})
            s['examples'].setdefault(p['graph'], f['saturated'])
            s['kinds'].add(f['kind'])
            s['second loop'].add(f['second loop'])
            s['graphs'].add(p['graph'])
            s['labellings'] += 1
            s['own'] = s['own'] or f['saturated is a pinch with all its lines']
    missing = {c: s for c, s in surfaces.items() if c not in reached}
    # DPS-type surfaces with a soft box line: reached with K and L on other lines
    extra = []
    for c, s in sorted(missing.items()):
        if s['kinds'] != {'DPS'}:
            continue
        for gname, sat in sorted(s['examples'].items()):
            basis = soft_line_basis(Graph(*gname.split('|')), sat)
            if basis is None:
                continue
            name = Graph(*gname.split('|'), basis=basis).name
            if c in reach_with_basis(name):
                extra.append({'graph': name, 'surface': c})
                reached[c] = True
    missing = {c: s for c, s in surfaces.items() if c not in reached}
    # scanned limits: on a pinch surface or not, against the flag used so far (all on-shell lines pinched)
    on_surface = sum(1 for c in reached if c in surfaces)
    flag_only = sorted(c for c, flag in reached.items() if flag and c not in surfaces)
    surface_only = sorted(c for c, flag in reached.items() if not flag and c in surfaces)
    summary = Counter(('/'.join(sorted(s['kinds'])), 'all on-shell lines pinched' if s['own'] else 'only with an on-shell line contracted')
                      for s in surfaces.values())
    out = {'graphs': len(parts), 'labellings': sum(p['labellings'] for p in parts),
           'tested by the programmes': sum(p['tested'] for p in parts),
           'pinch labellings': sum(len({json.dumps(f['lines'], sort_keys=True) for f in p['pinches']}) for p in parts),
           'distinct pinch surfaces': len(surfaces),
           'reached by the scanned regions': len(surfaces) - len(missing), 'not reached': len(missing),
           'DPS-type surfaces': sum(1 for s in surfaces.values() if 'DPS' in s['kinds']),
           'DPS-type surfaces not reached': sum(1 for s in missing.values() if 'DPS' in s['kinds']),
           'graphs with other loop momenta': extra,
           'limits of the scanned regions': len(reached), 'of these on a pinch surface': on_surface,
           'limits flagged as pinch that are not a surface': flag_only,
           'limits on a surface that were not flagged': surface_only,
           'by type': [{'kind': k, 'how': how, 'surfaces': n} for (k, how), n in sorted(summary.items())],
           'surfaces': [{'canonical': c, 'kinds': sorted(s['kinds']), 'second loop': sorted(s['second loop']),
                         'graphs': sorted(s['graphs']), 'labellings': s['labellings'], 'example': s['example'],
                         'all on-shell lines pinched': s['own'], 'reached': c in reached}
                        for c, s in sorted(surfaces.items())],
           'per graph': [{'graph': p['graph'], 'lines': p['lines'], 'labellings': p['labellings'], 'tested': p['tested'],
                          'pinches': len(p['pinches'])} for p in parts],
           'seconds': round(time.time() - t0, 1)}
    if out_path:
        with open(out_path, 'w') as f:
            json.dump(out, f, indent=1)
    print(f"{out['graphs']} graphs, {out['labellings']} labellings, {out['tested by the programmes']} pass the one-vertex condition")
    print(f"pinch labellings: {out['pinch labellings']}; distinct pinch surfaces: {out['distinct pinch surfaces']}; "
          f"reached by a scanned region: {out['reached by the scanned regions']}; not reached: {out['not reached']}")
    for row in out['by type']:
        print(f"   {row['kind']:8s} {row['surfaces']:4d}  {row['how']}")
    print(f"limits of scanned regions: {len(reached)}; on a pinch surface: {on_surface}; flagged before but no surface: "
          f"{len(flag_only)}; on a surface but not flagged before: {len(surface_only)}")
    print(f"DPS-type surfaces: {out['DPS-type surfaces']}; not reached: {out['DPS-type surfaces not reached']}; "
          f"reached only with other loop momenta: {len({e['surface'] for e in extra})} ({len(extra)} graph parametrisations)")
    by = Counter(('/'.join(sorted(s['kinds'])), '; '.join(sorted(s['second loop']))) for s in missing.values())
    for (k, sl), n in sorted(by.items()):
        print(f'   not reached: {n:4d}  {k}  {sl}')
    for c, s in sorted(missing.items()):
        if 'DPS' in s['kinds']:
            print('   NOT REACHED:', sorted(s['kinds']), '|', sorted(s['second loop']), '|', sorted(s['graphs'])[:3], '|', s['example'])
    for c in surface_only:
        print('   NOT FLAGGED BEFORE:', sorted(surfaces[c]['kinds']), '|', sorted(surfaces[c]['graphs'])[:3], '|', surfaces[c]['example'])
    print('seconds', out['seconds'])
    return out


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else None)
