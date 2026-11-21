#!/usr/bin/env python3
"""Item 1, part B: every scanned region of every graph, in exact polynomial arithmetic.

Regions are those of power.py and run_power.py: the scalings K_MODES of the box momentum K, the
scalings L_MODES of the additional loop momentum L, every routing (power.routings), two coefficient
draws (random.Random(1000 + draw)), the 54 graphs of graphs.py; and the 16 parametrisations with
other loop momenta of labellings.json with K = dps and L soft-type (run_power.py hhx, aax, zzx).

Momenta are built by power.momenta with t = lambda^(1/2) a formal variable, and q (the transverse
momentum of p3) multiplied by a second formal variable s; every line momentum and every squared
momentum is then an exact polynomial in t and s (poly.py). The limit lambda -> 0 of a region (its
labelling: hard, collinear, zero momentum) is power.surface, exact.

For every region:
  * the labels agree with the polynomials: a line is hard iff its squared momentum does not vanish
    at t = 0;
  * with bridge (H1, H2 joined by hard lines): the routing of p3 through hard lines
    (bridge.route_through_hard_lines) is applied to the momenta themselves, with K' = K + alpha p3,
    L' = L + beta p3 at s = 1; asserted: at s = 1 every line momentum equals the original one; every
    line that does not carry p3 (every non-hard line and the hard lines off the path) is independent
    of s, as a polynomial, at every t; every line of the path is hard, with a squared momentum that
    is nonzero and s-independent at t = 0; for n = p1 + p2 and n = 3 p1 + 2 p2, n.p of every line
    is independent of s (at fixed momentum fractions the axial denominators carry no q); hard lines
    with n.p = 0 at t = 0 are recorded, with the power of t of n.p. Control: a routing of p3 through a non-hard line is rejected by the same
    test (whenever the region has a non-hard line);
  * without bridge: every routing carries net p3 flux +1 across non-hard lines (bridge.cut_flux);
    the routing through hard lines raises NoHardPath; on DPS-type pinch regions with K at the DPS
    scaling and L hard (a hard correction inside one subprocess, the hard-correction control set) a
    line of the cut has a squared momentum whose leading coefficient in t depends on s (q enters a
    collinear denominator at leading power: the non-analytic case); for the other DPS-type regions
    this is recorded, not required.

Numerators: for each graph and each distinct hard path, at one region with that path and t = 2/37,
the numerators of the scan programs (power.numerators for HH and AA, power_zz.numerators for ZZ,
power_loops for closed ghost and quark loops) in the three gauges, with the rerouted momenta at
s = 0, 1, ..., m + 1: the (m + 1)-th finite difference vanishes exactly (a polynomial in q of degree
at most m), and the degree is recorded.

    python3 regions.py OUTPUT.json [NPROC]
"""
import itertools
import json
import os
import random
import sys
import time
from collections import Counter
from fractions import Fraction as F
from math import comb, gcd
from multiprocessing import Pool

import common as C
import bridge as B
from poly import Poly, T, S

P = C.P
G = C.G
import power_zz as Z           # noqa: E402
import power_loops as PL       # noqa: E402

AX = {'axial': P.AXIAL_N, 'axial2': P.AXIAL_M}
T0 = F(2, 37)


def pvec(v):
    return tuple(Poly.lift(c) for c in v)


def vlin(terms):
    out = (Poly(), Poly(), Poly(), Poly())
    for coef, vec in terms:
        out = tuple(a + coef * b for a, b in zip(out, vec))
    return out


def vsub_s1(v):
    return tuple(c.at(s=1) for c in v)


def bases(kmode, lmode, cp, cm, co, ct):
    K, L, q = P.momenta(kmode, lmode, cp, cm, co, T, P.X0, P.Y0, ct)
    Kv, Lv = pvec(P.sud(*K)), pvec(P.sud(*L))
    p1, p2 = pvec(P.sud(F(1), F(0), F(0), F(0))), pvec(P.sud(F(0), F(1), F(0), F(0)))
    Q1 = pvec(P.sud(Poly.const(P.X0), Poly.const(P.Y0), Poly.lift(q[0]) * S, Poly.lift(q[1]) * S))
    return {'K': Kv, 'L': Lv, 'p1': p1, 'p2': p2, 'Q1': Q1}


def line_vectors(graph, mom, base):
    return {name: vlin([(c, base[sym]) for sym, c in mom[name].items()]) for name in mom}


def verify_routing(graph, label, mom, base_new, original):
    """the test applied to a routing: the momenta reproduce the original ones at s = 1; every line
    that does not carry p3 is s-independent; the routing uses hard lines only, and each of them has
    a squared momentum that is nonzero and s-independent at t = 0. For n = p1 + p2 and
    n = 3 p1 + 2 p2, n.p of every line is s-independent (n has no transverse component); lines of the
    path with n.p = 0 at t = 0 are recorded with the power of t of n.p. Raises B.RoutingError."""
    v = line_vectors(graph, mom, base_new)
    for name, vec in v.items():
        if vsub_s1(vec) != original[name]:
            raise B.RoutingError(f'line {name}: the new parametrisation is not the same point of the region')
    report = {'hard lines off the path with n.p = 0 at t = 0': [], 'lines of the path with n.p = 0 at t = 0': []}
    for name, vec in v.items():
        carries = bool(mom[name].get('Q1', 0))
        if not carries:
            if any(c.depends_on_s() for c in vec):
                raise B.RoutingError(f'line {name} carries no p3 but depends on q')
        elif label[name] != 'H':
            raise B.RoutingError(f'non-hard line {name} carries p3')
        for gname, n in AX.items():
            nv = P.dot(vec, tuple(Poly.const(c) for c in n))
            if nv.depends_on_s():
                raise B.RoutingError(f'line {name}: n.p depends on q ({gname})')
            if label[name] == 'H' and nv.t_valuation() != 0:
                key = 'lines of the path with n.p = 0 at t = 0' if carries else 'hard lines off the path with n.p = 0 at t = 0'
                report[key].append(f'{name}:{gname}:t^{nv.t_valuation()}')
        if label[name] != 'H':
            continue
        d = P.dot(vec, vec)
        if d.t_valuation() != 0 or d.t_coefficient(0).depends_on_s():
            raise B.RoutingError(f'hard line {name}: squared momentum vanishes or depends on q at t = 0')
    return v, report


def new_base(base, alpha, beta):
    Q1s1 = vsub_s1(base['Q1'])
    out = dict(base)
    out['K'] = tuple(a + alpha * b for a, b in zip(base['K'], Q1s1))
    out['L'] = tuple(a + beta * b for a, b in zip(base['L'], Q1s1))
    return out


def mom_for_shift(graph, al, be):
    c = B.shifted(graph, al, be)
    out = {}
    for name, _, _, _ in graph.edges:
        m = {k: v for k, v in graph.mom[name].items() if k != 'Q1'}
        if c[name]:
            m['Q1'] = c[name]
        out[name] = m
    return out, c


def row(graph, draw, co, kmode, lmode, cp, cm, ct):
    key = f'{graph.name}/{draw}/{kmode}/{lmode}/{cp},{cm},{ct}'
    lab, surf = P.surface(graph, kmode, lmode, cp, cm, co, cperp=ct)
    base = bases(kmode, lmode, cp, cm, co, ct)
    orig = line_vectors(graph, graph.mom, base)
    orig1 = {n: vsub_s1(v) for n, v in orig.items()}
    rec = {'key': key, 'pinch': surf['pinch'], 'kind': surf['kind'], 'bridge': B.bridge(graph, lab)}
    on_shell = []
    for name, vec in orig1.items():
        d = P.dot(vec, vec)
        if d.is_zero():
            on_shell.append(name)
            if lab[name] == 'H':
                raise ArithmeticError(f'{key}: hard line {name} exactly on shell')
            continue
        if (d.t_valuation() == 0) != (lab[name] == 'H'):
            raise ArithmeticError(f'{key}: label {lab[name]} of {name} against valuation {d.t_valuation()}')
    rec['exactly on shell'] = on_shell
    nonhard = [n for n in lab if lab[n] != 'H']
    if rec['bridge']:
        rr = B.route_through_hard_lines(graph, lab)
        _, report = verify_routing(graph, lab, rr['mom'], new_base(base, rr['alpha'], rr['beta']), orig1)
        rec.update({'path': ' '.join(rr['path']), 'shift': [rr['alpha'], rr['beta']], **report})
        rec['control'] = 'no non-hard line'
        for al, be in itertools.product((0, 1, -1), repeat=2):
            mom_bad, c_bad = mom_for_shift(graph, al, be)
            if not any(c_bad[n] for n in nonhard):
                continue
            try:
                verify_routing(graph, lab, mom_bad, new_base(base, al, be), orig1)
            except B.RoutingError:
                rec['control'] = 'rejected'
                break
            raise ArithmeticError(f'{key}: a routing of p3 through a non-hard line passed the test')
        if nonhard and rec['control'] != 'rejected':
            raise ArithmeticError(f'{key}: no routing through a non-hard line was tested')
        rec['_rep'] = (draw, kmode, lmode, cp, cm, ct, rr['alpha'], rr['beta'], rr['mom'])
    else:
        fluxes = set()
        for al, be in itertools.product((0, 1, -1), repeat=2):
            cf = B.cut_flux(graph, lab, B.shifted(graph, al, be))
            fluxes.add(cf['flux'])
            if not cf['carrying p3']:
                raise ArithmeticError(f'{key}: no cut line carries p3')
        if fluxes != {1}:
            raise ArithmeticError(f'{key}: p3 flux {fluxes}')
        try:
            B.route_through_hard_lines(graph, lab)
            raise ArithmeticError(f'{key}: hard path without bridge')
        except B.NoHardPath:
            rec['negative control'] = 'NoHardPath'
        cf = B.cut_flux(graph, lab)
        rec['cut'] = ' '.join(cf['cut'])
        leading = []
        for name in cf['carrying p3']:
            d = P.dot(orig[name], orig[name])
            if not d.is_zero() and d.leading_in_t().depends_on_s():
                leading.append(name)
        rec['q at leading power in'] = leading
        if surf['pinch'] and surf['kind'] == 'DPS' and kmode == 'dps' and lmode == 'hard' and not leading:
            raise ArithmeticError(f'{key}: DPS-type region at the DPS scaling without leading q dependence')
    return rec


# ---------------------------------------------------------------------------------------------
# numerators
# ---------------------------------------------------------------------------------------------
def _ints(vectors):
    D = 1
    for v in vectors:
        for c in v:
            D = D * c.denominator // gcd(D, c.denominator)
    return D


def finite_difference_degree(values, m):
    """values f(0..m+1) (lists of Fractions of equal length): asserts that the (m+1)-th difference
    vanishes; returns the smallest r <= m + 1 with vanishing r-th difference, minus one (the degree;
    -1 if all values are zero)"""
    rows = [list(v) for v in values]
    if len(rows) != m + 2:
        raise ValueError('need m + 2 values')
    top = [sum((-1) ** (m + 1 - k) * comb(m + 1, k) * rows[k][i] for k in range(m + 2)) for i in range(len(rows[0]))]
    if any(top):
        raise ArithmeticError('the numerator is not a polynomial of degree <= m in q')
    diff = rows
    r = 0
    while any(any(x) for x in diff):
        diff = [[b - a for a, b in zip(diff[k], diff[k + 1])] for k in range(len(diff) - 1)]
        r += 1
    return r - 1


def numerator_values(graph, process, gauge, mom_rr, base, tag=None):
    """flattened exact numerator values at t = T0 and s = 0..m+1, and m"""
    nlines = len(graph.edges)
    m = 2 * nlines + 4 + (2 * nlines if gauge else 0)
    vecs = []
    for sj in range(m + 2):
        v = {n: tuple(c.value(T0, sj) for c in vec) for n, vec in line_vectors(graph, mom_rr, base).items()}
        q = (base['Q1'][1].value(T0, sj), base['Q1'][2].value(T0, sj))       # transverse components of p3
        vecs.append((v, q))
    allv = [c for v, q in vecs for vec in v.values() for c in vec] + [F(1)]
    D = _ints([allv])
    p1, p2 = (1, 0, 0, 1), (1, 0, 0, -1)
    out = []
    for v, q in vecs:
        mom = {n: tuple(int(c * D) for c in vec) for n, vec in v.items()}
        ints = {'p1': tuple(D * c for c in p1), 'p2': tuple(D * c for c in p2)}
        if process in ('HH', 'AA'):
            model = 'H' if process == 'HH' else 'A'
            if tag:
                num = PL.numerator_function(tag[:-1], 1 if tag[-1] == '+' else -1, model)
                tensors = num(graph, mom, ints, gauge)
            else:
                tensors = P.numerators(graph, mom, ints, gauge, model)
            out.append([F(x) for Tn in tensors for x in Tn.flatten()])
        else:
            res, _ = Z.numerators(graph, mom, ints, D, q, gauge)
            (_, d1), (_, d2) = Z.z_polarisations(ints, D, q, P.X0, P.Y0)
            out.append([F(x, d1 * d2) for pol in res for gz in pol for x in gz])
    return out, m


def numerator_checks(graph, reps):
    """reps: {path: representative} -> list of results"""
    zz_names = {g.name for g in Z.all_graphs()}
    loop_names = {g.name for g in PL.loop_graphs()}
    results = []
    for path, (draw, kmode, lmode, cp, cm, ct, al, be, mom_rr) in sorted(reps.items()):
        co = P.coefficients(random.Random(1000 + draw))
        base = new_base(bases(kmode, lmode, cp, cm, co, ct), al, be)
        jobs = []
        for gname, gauge in C.GAUGES.items():
            jobs += [('HH', gname, gauge, None), ('AA', gname, gauge, None)]
            if graph.name in zz_names:
                jobs.append(('ZZ', gname, gauge, None))
            if graph.name in loop_names:
                for tag, _, _ in PL.variants(gauge):
                    jobs += [('HH', gname, gauge, tag), ('AA', gname, gauge, tag)]
        for process, gname, gauge, tag in jobs:
            vals, m = numerator_values(graph, process, gauge, mom_rr, base, tag)
            deg = finite_difference_degree(vals, m)
            results.append({'path': path, 'region': f'{draw}/{kmode}/{lmode}/{cp},{cm},{ct}',
                            'process': process + (f'#{tag}' if tag else ''), 'gauge': gname, 'm': m, 'degree in q': deg})
    return results


# ---------------------------------------------------------------------------------------------
def work(job):
    name, kmodes, lmodes = job
    g = G.from_name(name)
    rows, reps = [], {}
    for draw in C.DRAWS:
        co = P.coefficients(random.Random(1000 + draw))
        for kmode in kmodes:
            for lmode in lmodes:
                for cp, cm, ct in P.routings(kmode, lmode):
                    r = row(g, draw, co, kmode, lmode, cp, cm, ct)
                    rep = r.pop('_rep', None)
                    if rep and r['path'] not in reps:
                        reps[r['path']] = rep
                    rows.append(r)
    nums = numerator_checks(g, reps)
    return {'graph': name, 'rows': rows, 'numerators': nums}


def summarise(parts, expected_keys):
    keys = [r['key'] for p in parts for r in p['rows']]
    if sorted(keys) != sorted(expected_keys) or len(set(keys)) != len(keys):
        raise ArithmeticError('the processed regions are not the full list')
    rows = [r for p in parts for r in p['rows']]
    cnt = Counter()
    for r in rows:
        cnt['regions'] += 1
        cnt['with bridge' if r['bridge'] else 'without bridge'] += 1
        if r['pinch']:
            cnt['on a pinch surface'] += 1
            cnt[f"on a pinch surface, {'with' if r['bridge'] else 'without'} bridge"] += 1
            if (r['kind'] == 'SPS') != r['bridge']:
                raise ArithmeticError(f"{r['key']}: pinch kind {r['kind']} against bridge {r['bridge']}")
        if r['bridge']:
            cnt[f"bridge: control {r['control']}"] += 1
            if r['hard lines off the path with n.p = 0 at t = 0']:
                cnt['bridge: a hard line off the path with n.p = 0 at t = 0'] += 1
            if r['lines of the path with n.p = 0 at t = 0']:
                cnt['bridge: a line of the path with n.p = 0 at t = 0'] += 1
                for item in r['lines of the path with n.p = 0 at t = 0']:
                    cnt[f"bridge: n.p of a line of the path of order {item.split(':')[2]}"] += 1
        else:
            if r['pinch'] and r['kind'] == 'DPS':
                cnt['DPS-type pinch'] += 1
                kl = f"K = {r['key'].split('/')[2]}, L {'hard' if r['key'].split('/')[3] == 'hard' else 'not hard'}"
                cnt[f"DPS-type pinch, {kl}"] += 1
                if r['q at leading power in']:
                    cnt[f"DPS-type pinch, {kl}, q in a non-hard denominator at leading power"] += 1
        if r['exactly on shell']:
            cnt['some line exactly on shell'] += 1
    paths = Counter()
    for r in rows:
        if r['bridge']:
            paths[(r['key'].split('/')[0], r['path'])] += 1
    np_zero = sorted({(r['key'], tuple(r['hard lines off the path with n.p = 0 at t = 0'])) for r in rows
                      if r['bridge'] and r['hard lines off the path with n.p = 0 at t = 0']})
    return dict(cnt), paths, np_zero


def main(out_path, nproc=2):
    t0 = time.time()
    names = [g.name for g in G.all_graphs()]
    if len(names) != 54:
        raise ArithmeticError('the graph list is not the list of 54 graphs')
    with open(os.path.join(C.SCAN, 'labellings.json')) as f:
        xnames = sorted({e['graph'] for e in json.load(f)['graphs with other loop momenta']})
    jobs = [(n, list(P.K_MODES), list(P.L_MODES)) for n in names] + [(n, ['dps'], list(P.SOFT_TYPE)) for n in xnames]
    expected = C.region_keys(names) + C.region_keys(xnames, ['dps'], list(P.SOFT_TYPE))
    with Pool(nproc) as pool:
        parts = pool.map(work, jobs, chunksize=1)
    if [p['graph'] for p in parts] != [j[0] for j in jobs]:
        raise ArithmeticError('a graph is missing')
    counts, paths, np_zero = summarise(parts, expected)
    nums = [dict(n, graph=p['graph']) for p in parts for n in p['numerators']]
    if {n['graph'] for n in nums} != {p['graph'] for p in parts if any(r['bridge'] for r in p['rows'])}:
        raise ArithmeticError('a graph with bridge regions has no numerator check')
    out = {
        'what': 'item 1, part B: every scanned region, exact polynomials in t = lambda^(1/2) and s (q -> s q)',
        'graphs': names, 'graphs with other loop momenta': xnames,
        'x': str(P.X0), 'y': str(P.Y0), 't for numerators': str(T0),
        'regions per graph': {p['graph']: len(p['rows']) for p in parts},
        'region keys sha256': C.sha256_of(sorted(r['key'] for p in parts for r in p['rows'])),
        'counts': counts,
        'distinct hard paths': len(paths),
        'hard paths (graph, path of p3 from H2 to H1, regions)': [[g, pth, n] for (g, pth), n in sorted(paths.items())],
        'bridge regions with a hard line off the path of vanishing n.p at t = 0 (q-independent)': [[k, list(v)] for k, v in np_zero],
        'numerator checks': len(nums),
        'numerator checks by process and gauge': dict(Counter(f"{n['process'].split('#')[0]} {'loop ' if '#' in n['process'] else ''}{n['gauge']}" for n in nums)),
        'numerator degree in q: maximum': max(n['degree in q'] for n in nums),
        'numerator degree in q: distribution': dict(Counter(str(n['degree in q']) for n in nums)),
        'numerators': nums,
        'failures': [],
    }
    digest = C.write_json(out_path, out)
    for k, v in sorted(counts.items()):
        print(f'  {k}: {v}')
    print('distinct hard paths', len(paths), '| numerator checks', len(nums), '| max degree', out['numerator degree in q: maximum'])
    print('hard lines off the path with n.p = 0 at t = 0 in', len(np_zero), 'bridge regions')
    print('sha256', digest, 'seconds', round(time.time() - t0, 1))
    return out


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 2)
