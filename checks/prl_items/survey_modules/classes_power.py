#!/usr/bin/env python3
"""Classes of regions of the two-loop graphs, gauge by gauge: power, scale, kind of scaling.

    python3 classes_power.py hh|aa|zz        needs the row files of run_power.py; writes classes_<process>.json

A class is (type of pinch surface, reduced diagram, hard subgraphs, scaling of K, scaling of L).
Only rows on a pinch surface enter (the others are regions around points where the contour is not
pinched). Everything is stated gauge by gauge: in a given gauge the amplitude is the sum of its
graphs, and each graph is bounded by its pointwise power P, so the classes with P <= 0 in one gauge
are a complete list for the scalings scanned in that gauge. No statement about single classes is
carried from one gauge to another.

A row that is leading in its gauge is tested for scale (scalings.py) with the denominators of that
gauge: the propagators, and in an axial gauge also the denominators n.q of the gluon lines.

  no scale    the leading denominators are homogeneous under a rescaling that changes a transverse
              exponent: the integral of the leading integrand vanishes in dimensional regularisation;
  rapidity    they are homogeneous under a rescaling of plus and minus components only;
  isolated    neither.

The power of a class in a gauge is the smallest P among its rows that are not without scale.
"""
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F

import scalings as S
from graphs import from_name

PROCESS = sys.argv[1] if len(sys.argv) > 1 else 'hh'
# gluon graphs; ghost and quark loops; graphs with other loop momenta (soft box line)
PARTS = [PROCESS] + ([PROCESS + 'loops'] if PROCESS in ('hh', 'aa') else []) + [PROCESS + 'x']
GAUGES = {'Feynman': [f'power_{p}_feynman.json' for p in PARTS], 'axial n=p1+p2': [f'power_{p}_axial.json' for p in PARTS],
          'axial n=3p1+2p2': [f'power_{p}_axial2.json' for p in PARTS]}
AXIAL = [g for g in GAUGES if g != 'Feynman']
COMPONENTS = {'hh': ('0', '2'), 'aa': ('0', '2'), 'zz': ('v2+a2', 'va')}[PROCESS]

_lines_cache = {}


def fam(L):
    return L[:-1] if L[-1] in '+-' and not L.startswith('h(') else L


def row_kind(r, gname):
    """'' for a row that is not leading in its gauge; else isolated, rapidity or no scale"""
    if not r['flags']:
        return ''
    lines = ()
    if gname != 'Feynman':
        if r['graph'] not in _lines_cache:
            _lines_cache[r['graph']] = S.gauge_lines_of(r['graph'], PROCESS)
        lines = _lines_cache[r['graph']]
    v, base = S.named_vector(r['K'], r['L'])
    kind = S.kind_of_scaling(from_name(r['graph'].split('#')[0]), base, tuple(r['c']), v, lines)
    return 'no scale' if kind == 'dimensional' else kind


def load():
    """table[class][gauge] = {'P': {component: smallest power with a scale}, 'kinds': set,
    'no scale': number of leading rows without scale, 'graphs': set, 'blind': bool, 'rows': set}"""
    table = defaultdict(lambda: defaultdict(lambda: {'P': {}, 'kinds': set(), 'no scale': 0, 'graphs': set(),
                                                     'blind': True, 'rows': set()}))
    for gname, paths in GAUGES.items():
        for path in paths:
            with open(path) as f:
                rows = json.load(f)['rows']
            for r in rows:
                if not r['pinch']:
                    continue
                blobs = tuple(sorted((','.join(b['legs']) or 'jet', b['scale'], b['loops']) for b in r['blobs']))
                key = (r['kind'], r['K'], fam(r['L']), r['signature'], blobs)
                cell = table[key][gname]
                kind = row_kind(r, gname)
                if kind == 'no scale':
                    cell['no scale'] += 1
                    continue
                for nu in COMPONENTS:
                    if r['P'][nu] is None:
                        continue
                    p = F(r['P'][nu])
                    if nu not in cell['P'] or p < cell['P'][nu]:
                        cell['P'][nu] = p
                if kind:
                    cell['kinds'].add(kind)
                    cell['graphs'].add(r['graph'])
                    cell['blind'] &= r['flags']['pT blind']
                    cell['rows'].add((kind, r['graph'].split('#')[0], r['K'], r['L'], tuple(r['c'])))
    return table


def leading(cell):
    return bool(cell['P']) and min(cell['P'].values()) <= 0


def ends(cell):
    """for a class on a rapidity overlap (covariant denominators): the scalings at the ends"""
    out = set()
    for kind, gname, K, L, c in sorted(cell['rows']):
        if kind == 'rapidity':
            v, base = S.named_vector(K, L)
            out.update(S.ends_of_flat(from_name(gname), base, c, v))
    return sorted(out)


def verdict(key):
    """what the class is, from its surface and scalings alone"""
    surface_type, K, L, sig, blobs = key
    in_jet = [b for b in blobs if b[2] >= 1 and (b[1].startswith('only momenta collinear') or b[1] == 'no momentum')]
    in_hard = [b for b in blobs if b[2] >= 1 and b[1] == 'hard scale']
    if surface_type == 'SPS':
        return ('A', 'SPS type: one hard subgraph with S1 and S2')
    if K != 'dps':
        return ('?', 'UNCLASSIFIED')
    if L == 'hard':
        if in_jet:
            return ('J', 'hard loop inside a jet: on a daughter, at the splitting vertex or on the incoming gluon')
        if in_hard:
            return ('S2', 'hard region: one-loop correction to H1 or H2')
        return ('?', 'UNCLASSIFIED')
    if L in ('c1', 'c2'):
        if blobs:
            return ('S2', 'collinear region: gluon attached outside its jet, the lines it meets being hard')
        return ('S2', 'collinear region: second loop inside its jet')
    if L in ('soft', 'glauber', 'usoft'):
        name = {'soft': 'soft', 'glauber': 'Glauber', 'usoft': 'ultrasoft'}[L]
        if blobs:
            return ('V', f'{name} gluon attached to a hard vertex or to a hard line')
        return ('S2', f'{name} region')
    if L in ('h(1,2,1)', 'h(2,1,1)'):
        return ('R', 'scaling between a collinear and the Glauber scaling' + (', attached to a hard vertex' if blobs else ''))
    return ('?', 'UNCLASSIFIED')


def main():
    table = load()
    out = []
    summary = {g: Counter() for g in GAUGES}
    noscale = Counter()
    for key, per in table.items():
        where = [g for g in GAUGES if leading(per[g])]
        for g in GAUGES:
            if not leading(per[g]) and per[g]['no scale']:
                noscale[g] += 1
        if not where:
            continue
        code, text = verdict(key)
        kinds = {g: ('isolated' if 'isolated' in per[g]['kinds'] else 'rapidity' if 'rapidity' in per[g]['kinds'] else 'not evaluated')
                 for g in where}
        for g in where:
            summary[g][(code, text, kinds[g])] += 1
        out.append({'type': key[0], 'K': key[1], 'L': key[2], 'surface': key[3], 'hard subgraphs': [list(b) for b in key[4]],
                    'leading in': where, 'kind': kinds,
                    'ends of the overlap': ends(per['Feynman']) if kinds.get('Feynman') == 'rapidity' else [],
                    'power': {g: {nu: str(p) for nu, p in per[g]['P'].items()} for g in GAUGES if per[g]['P']},
                    'leading rows without scale': {g: per[g]['no scale'] for g in GAUGES if per[g]['no scale']},
                    'graphs': sorted(set().union(*[per[g]['graphs'] for g in where])),
                    'pT blind': all(per[g]['blind'] for g in where),
                    'verdict': code, 'reason': text})
    out.sort(key=lambda o: (o['verdict'], o['type'], o['K'], o['L'], o['surface']))
    lists = {g: sorted((o['type'], o['K'], o['L'], o['surface'], json.dumps(o['hard subgraphs'])) for o in out if g in o['leading in'])
             for g in GAUGES}
    result = {'process': PROCESS, 'classes': out,
              'leading classes with a scale': {g: len(lists[g]) for g in GAUGES},
              'the two axial gauges have the same leading classes': lists[AXIAL[0]] == lists[AXIAL[1]],
              'classes whose leading rows are all without scale': dict(noscale),
              'summary': {g: [{'verdict': c, 'reason': t, 'kind': k, 'classes': n} for (c, t, k), n in sorted(summary[g].items())]
                          for g in GAUGES}}
    with open(f'classes_{PROCESS}.json', 'w') as f:
        json.dump(result, f, indent=1)
    print(PROCESS, '- classes on a pinch surface that are leading and have a scale, gauge by gauge')
    keys = sorted({k for g in GAUGES for k in summary[g]})
    print('   ' + '  '.join(f'{g[:14]:>14s}' for g in GAUGES) + '   kind (Feynman | axial)   class')
    for k in keys:
        fk = next((kk[2] for kk in summary['Feynman'] if kk[:2] == k[:2]), '-')
        ak = next((kk[2] for kk in summary[AXIAL[0]] if kk[:2] == k[:2]), '-')
        if k != next(kk for kk in keys if kk[:2] == k[:2]):
            continue
        counts = [sum(n for kk, n in summary[g].items() if kk[:2] == k[:2]) for g in GAUGES]
        print('   ' + '  '.join(f'{n:14d}' for n in counts) + f'   {fk:9s} | {ak:9s}   [{k[0]}] {k[1]}')
    print('   ' + '  '.join(f'{len(lists[g]):14d}' for g in GAUGES) + '   total')
    print('   ' + '  '.join(f'{noscale[g]:14d}' for g in GAUGES) + '   classes whose leading rows are all without scale')
    print('   the two axial gauges have the same leading classes:', result['the two axial gauges have the same leading classes'])
    return result


if __name__ == '__main__':
    main()
