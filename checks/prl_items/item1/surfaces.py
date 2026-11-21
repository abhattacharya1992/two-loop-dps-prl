#!/usr/bin/env python3
"""Item 1, part A: every pinch surface of every two-loop graph that contains the box.

For each of the 54 graphs of graphs.py, every labelling that passes the one-vertex condition is
decided by the linear programmes (labellings.labellings, power.classify), exactly as in
labellings.py. Each pinch labelling is saturated (labellings.saturate: the labels of all lines at
generic points of the surface, one saturated labelling per chamber). For every saturated labelling:

  1. bridge  <=>  the reduced diagram is of single-scattering type (S1 and S2 at one vertex);
  2. with bridge: a path of hard lines H2 -> H1 and the integer shift (K, L) -> (K + alpha p3,
     L + beta p3) that sends p3 along it only (bridge.route_through_hard_lines, verified line by
     line); at an exact rational interior point of the surface (labellings._interior) every hard
     line is off shell (nonzero p²). Axial denominators n.p may vanish for either
     n = p1 + p2 or n = 3 p1 + 2 p2, especially at equal-mass kinematics;
     zeros on and off the path are recorded, not rejected. This does not affect
     the covariant-gauge hard-path analyticity argument;
  3. without bridge: the lines leaving the hard component of H1 are all non-hard and carry net p3
     flux +1 in the stored routing and in the eight routings shifted by (alpha, beta) in {-1,0,1}^2.

    python3 surfaces.py OUTPUT.json [NPROC]
"""
import itertools
import sys
import time
from collections import Counter
from fractions import Fraction as F
from multiprocessing import Pool

import common as C
import bridge as B
import labellings as L

P = C.P
G = C.G


def interior_point(graph, sat):
    """an exact interior point (8 components of K and L) of the surface of a saturated labelling,
    and the Sudakov components of every line there"""
    forms = L.line_forms(graph)
    rows, rhs, ineq = [], [], []
    for name, lab in sat.items():
        if lab == 'H':
            continue
        comps = forms[name]
        zero = {'S': (0, 1, 2, 3), '1': (1, 2, 3), '2': (0, 2, 3)}[lab[0]]
        for c in zero:
            rows.append(comps[c][0])
            rhs.append(-comps[c][1])
        if lab != 'S':
            c = 0 if lab[0] == '1' else 1
            ineq.append((1 if lab[1] == '+' else -1, comps[c][0], comps[c][1]))
    sol = L._solve_affine(rows, rhs, 8)
    if sol is None:
        raise ArithmeticError('saturated labelling without solution')
    x0, null = sol
    point = L._interior(x0, null, ineq, 1)
    if point is None:
        raise ArithmeticError('saturated labelling without interior point')
    vecs = {}
    for name, comps in forms.items():
        vecs[name] = tuple(sum(F(a) * point[j] for j, a in enumerate(row)) + const for row, const in comps)
        if L.label_of(vecs[name]) != sat[name]:
            raise ArithmeticError(f'interior point does not reproduce the label of {name}')
    return point, vecs


def check_saturated(graph, sat, raw_kind):
    out = {'bridge': B.bridge(graph, sat)}
    res = P.classify(graph, sat)                         # predicate of the general argument (reduced.py)
    out['kind (saturated)'] = res['kind']
    if res['kind'] is not None and (res['kind'] == 'SPS') != out['bridge']:
        raise ArithmeticError('bridge and reduced-diagram type disagree')
    if raw_kind is not None and (raw_kind == 'SPS') != out['bridge']:
        raise ArithmeticError(f'bridge {out["bridge"]} but the pinch labelling is of type {raw_kind}')
    _, vecs = interior_point(graph, sat)
    if out['bridge']:
        rec = B.route_through_hard_lines(graph, sat)
        out['path'] = rec['path']
        out['shift'] = (rec['alpha'], rec['beta'])
        on_path = {p.split(':')[0] for p in rec['path']}
        out['hard lines off the path with n.p = 0'] = []
        out['hard lines on the path with n.p = 0'] = []
        for name, lab in sat.items():
            if lab != 'H':
                continue
            a, c, px, py = vecs[name]
            v = P.sud(a, c, px, py)
            if P.dot(v, v) == 0:
                raise ArithmeticError(f'hard line {name} on shell at the interior point')
            for gname, n in (('axial', P.AXIAL_N), ('axial2', P.AXIAL_M)):
                if P.dot(v, n) == 0:
                    if name in on_path:
                        out['hard lines on the path with n.p = 0'].append(f'{name}:{gname}')
                    else:
                        out['hard lines off the path with n.p = 0'].append(f'{name}:{gname}')
        try:                                             # a hard path must not exist in the other direction either
            B.cut_flux(graph, sat)
            raise ArithmeticError('cut_flux accepted a labelling with bridge')
        except B.RoutingError:
            pass
    else:
        fluxes = set()
        carrying = set()
        for al, be in itertools.product((0, 1, -1), repeat=2):
            cf = B.cut_flux(graph, sat, B.shifted(graph, al, be))
            fluxes.add(cf['flux'])
            if not cf['carrying p3']:
                raise ArithmeticError('no cut line carries p3')
            carrying.add(tuple(cf['carrying p3']))
            if cf['external'] != -1:
                raise ArithmeticError('the hard component of H1 has the wrong external p3')
        if fluxes != {1}:
            raise ArithmeticError(f'p3 flux across the cut {fluxes}')
        out['cut'] = B.cut_flux(graph, sat)['cut']
        try:
            B.route_through_hard_lines(graph, sat)
            raise ArithmeticError('a hard path was found without bridge')
        except B.NoHardPath:
            pass
    return out


def work(name):
    g = G.Graph(*name.split('|'))
    tested = 0
    pinch_labellings = 0
    records = []
    for label in L.labellings(g):
        tested += 1
        res = P.classify(g, label)
        if not res['pinch']:
            continue
        pinch_labellings += 1
        chambers = L.saturate(g, label)
        if not chambers:
            raise ArithmeticError('pinch labelling without chamber')
        for sat in chambers:
            r = check_saturated(g, sat, res['kind'])
            r['canonical'] = L.canonical(g, sat)
            r['raw kind'] = res['kind']
            r['raw bridge'] = B.bridge(g, label)
            records.append(r)
    return {'graph': name, 'tested': tested, 'pinch labellings': pinch_labellings, 'records': records}


def main(out_path, nproc=2):
    t0 = time.time()
    names = [g.name for g in G.all_graphs()]
    if len(names) != 54:
        raise ArithmeticError('the graph list is not the list of 54 graphs')
    with Pool(nproc) as pool:
        parts = pool.map(work, names, chunksize=1)
    if [p['graph'] for p in parts] != names:
        raise ArithmeticError('a graph is missing')
    surfaces = {}
    counts = Counter()
    raw_vs_sat = Counter()
    for p in parts:
        for r in p['records']:
            counts['saturated labellings'] += 1
            counts['with bridge' if r['bridge'] else 'without bridge'] += 1
            if r.get('hard lines off the path with n.p = 0'):
                counts['with bridge, a hard line off the path with n.p = 0'] += 1
            if r.get('hard lines on the path with n.p = 0'):
                counts['with bridge, a hard line on the path with n.p = 0'] += 1
            raw_vs_sat[f"raw labelling bridge={r['raw bridge']}, saturated bridge={r['bridge']}"] += 1
            s = surfaces.setdefault(r['canonical'], {'bridge': set(), 'graphs': set(), 'paths': set(), 'cuts': set(),
                                                     'raw kinds': set()})
            s['bridge'].add(r['bridge'])
            s['graphs'].add(p['graph'])
            s['raw kinds'].add(r['raw kind'])
            if r['bridge']:
                s['paths'].add(f"{p['graph']}: " + ' '.join(r['path']))
            else:
                s['cuts'].add(f"{p['graph']}: " + ' '.join(r['cut']))
    for c, s in surfaces.items():
        if len(s['bridge']) != 1:
            raise ArithmeticError('one surface with and without bridge')
    out = {
        'what': 'item 1, part A: every pinch surface of the 54 graphs; bridge <=> SPS type; routing of p3 through hard lines',
        'x': str(P.X0), 'y': str(P.Y0),
        'graphs': names,
        'per graph': [{'graph': p['graph'], 'labellings tested': p['tested'], 'pinch labellings': p['pinch labellings'],
                       'saturated labellings': len(p['records']),
                       'with bridge': sum(1 for r in p['records'] if r['bridge'])} for p in parts],
        'labellings tested': sum(p['tested'] for p in parts),
        'pinch labellings': sum(p['pinch labellings'] for p in parts),
        'saturated labellings': counts['saturated labellings'],
        'saturated labellings with bridge': counts['with bridge'],
        'saturated labellings without bridge': counts['without bridge'],
        'raw versus saturated bridge': dict(raw_vs_sat),
        'saturated labellings with bridge and a hard line off the path with n.p = 0 at the interior point':
            counts['with bridge, a hard line off the path with n.p = 0'],
        'saturated labellings with bridge and a hard line on the path with n.p = 0 at the interior point':
            counts['with bridge, a hard line on the path with n.p = 0'],
        'distinct surfaces': len(surfaces),
        'distinct surfaces with bridge (SPS type)': sum(1 for s in surfaces.values() if True in s['bridge']),
        'distinct surfaces without bridge (DPS type)': sum(1 for s in surfaces.values() if False in s['bridge']),
        'failures': [],
        'surfaces': [{'canonical': c, 'bridge': next(iter(s['bridge'])), 'raw kinds': sorted(map(str, s['raw kinds'])),
                      'graphs': sorted(s['graphs']),
                      'example route of p3 (hard lines, sign of stored direction)': sorted(s['paths'])[:1],
                      'example cut (non-hard lines)': sorted(s['cuts'])[:1]}
                     for c, s in sorted(surfaces.items())],
    }
    digest = C.write_json(out_path, out)
    print(f"{len(names)} graphs; {out['labellings tested']} labellings tested; {out['pinch labellings']} pinch labellings; "
          f"{out['saturated labellings']} saturated ({out['saturated labellings with bridge']} with bridge, "
          f"{out['saturated labellings without bridge']} without)")
    print(f"distinct surfaces {out['distinct surfaces']}: with bridge {out['distinct surfaces with bridge (SPS type)']}, "
          f"without {out['distinct surfaces without bridge (DPS type)']}")
    print('raw versus saturated:', dict(raw_vs_sat))
    print('sha256', digest, 'seconds', round(time.time() - t0, 1))
    return out


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 2)
