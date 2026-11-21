#!/usr/bin/env python3
"""Markdown tables for the item-2 note, generated from results/power.json and results/coverage.json
(nothing typed by hand). Powers P are those of power.py: P = 0 is the power of the one-loop DPS term,
P >= 1 suppressed; 'nu0/nu2' gives P for the helicity components nu = 0 and |nu| = 2; '-' means
that the combination vanishes identically.

    python3 tables.py results/tables.md
"""
import sys
from collections import defaultdict

import common2

GAUGE_ORDER = ['feynman', 'covariant xi=3', 'axial n=p1+p2', 'light-cone n=(5,3,4,0)']


def fmt(p):
    return '/'.join('-' if p[k] is None else p[k] for k in ('0', '2'))


def minp(ps):
    """component-wise minimum over a list of power dicts (None counts as +infinity)"""
    out = {}
    for k in ('0', '2'):
        vals = [int(p[k]) for p in ps if p[k] is not None]
        out[k] = None if not vals else str(min(vals))
    return out


def main(out_path):
    pw = common2.read_json('results/power.json')
    cov = common2.read_json('results/coverage.json')
    lines = []
    w = lines.append
    # 1. graph by graph, soft scaling, minimum over the two draws
    w('### Graph-by-graph powers at the soft scaling (minimum over the two coefficient draws)\n')
    w('Default routing (diagrams.Diagram); for a jet end at a splitting both routings are in the next table.\n')
    data = defaultdict(list)
    sums = defaultdict(list)
    for r in pw['results']:
        if r['scaling'] != 'soft':
            continue
        for j in r['jet ends']:
            tag = f"{j['far end']} E={j['E']}"
            if j['E'] in ('leg1', 'leg2', 'a1', 'a2'):
                tag += ' (' + ('far-end lines at DPS scaling' if j['far-end upstream lines at the DPS scaling']
                               else 'soft momentum through a far-end daughter') + ')'
            for key in ('eik', 'sum - eik', 'contact + tip', 'sum K', 'R-term', 'sum G - eik G'):
                if key in j:
                    sums[(r['model'], tag, key, r['gauge'])].append(j[key])
            if j['routing'] != 'default':
                continue
            for g, p in j['graphs'].items():
                data[(r['model'], g, r['gauge'])].append(p)
    for model in ('H', 'A'):
        w(f'\n**{model}** (rows: graph src -> dst; columns: gauge; entries P(nu = 0)/P(|nu| = 2))\n')
        w('| graph | ' + ' | '.join(GAUGE_ORDER) + ' |')
        w('|---|' + '---|' * len(GAUGE_ORDER))
        graphs = sorted({g for (m, g, _) in data if m == model})
        for g in graphs:
            w(f'| {g} | ' + ' | '.join(fmt(minp(data[(model, g, ga)])) for ga in GAUGE_ORDER) + ' |')
    w('\n### Sums over the far-end attachments at the soft scaling (minimum over the two draws)\n')
    for model in ('H', 'A'):
        w(f'\n**{model}**\n')
        w('| far end, jet end | quantity | ' + ' | '.join(GAUGE_ORDER) + ' |')
        w('|---|---|' + '---|' * len(GAUGE_ORDER))
        keys = sorted({(fe, q) for (m, fe, q, _) in sums if m == model})
        for fe, q in keys:
            w(f'| {fe} | {q} | ' + ' | '.join(fmt(minp(sums[(model, fe, q, ga)])) if sums[(model, fe, q, ga)] else ''
                                             for ga in GAUGE_ORDER) + ' |')
    # 2. double sum
    w('\n### Both ends on the subsystems: sum over E in S2 and F in S1 (soft scaling, minimum over draws)\n')
    w('| model | quantity | ' + ' | '.join(GAUGE_ORDER) + ' |')
    w('|---|---|' + '---|' * len(GAUGE_ORDER))
    dd = defaultdict(list)
    for r in pw['results']:
        if r['scaling'] == 'soft':
            for q, p in r['double'].items():
                dd[(r['model'], q, r['gauge'])].append(p)
    for model in ('H', 'A'):
        for q in ('eik x eik', 'sum - eik x eik'):
            w(f'| {model} | {q} | ' + ' | '.join(fmt(minp(dd[(model, q, ga)])) for ga in GAUGE_ORDER) + ' |')
    # 3. sectors
    w('\n### Polarisation sectors (Feynman gauge, soft scaling, minimum over draws), far end S1\n')
    w('Sector (s_k, s_r) of the upstream lines k and r; S: the line momentum at the far end (scalar '
      'polarisation), Sbar: at the splitting, T: the p^2 term.\n')
    sec = defaultdict(list)
    zero = defaultdict(list)
    for r in pw['results']:
        for s in r['sectors']:
            if s['far end'] != 'S1':
                continue
            key = (r['model'], s['E'], tuple(s['sector']))
            sec[key].append(s)
    for model in ('H', 'A'):
        for E in ('kb', 'rb'):
            w(f'\n**{model}, jet end {E}**\n')
            w('| sector | k | r | H1 (contact) | T1 (tip) | contact + tip | eik | sum - eik |')
            w('|---|---|---|---|---|---|---|---|')
            for skey in sorted({k[2] for k in sec if k[0] == model and k[1] == E}):
                ss = sec[(model, E, skey)]
                gp = lambda F: fmt(minp([s['graphs'][F] for s in ss]))
                ct = fmt(minp([s['contact + tip'] for s in ss]))
                if all(s['contact + tip exactly zero'] for s in ss):
                    ct = '0 exactly'
                w(f'| {skey[0]}, {skey[1]} | {gp("k")} | {gp("r")} | {gp("H1")} | {gp("T1")} | {ct} | '
                  f'{fmt(minp([s["eik"] for s in ss]))} | {fmt(minp([s["sum - eik"] for s in ss]))} |')
    # 4. other scalings: single graphs with a soft line at an effective vertex
    w('\n### Other soft-type scalings: smallest P of a single graph with a soft line at an effective vertex\n')
    w('| scaling | ' + ' | '.join(GAUGE_ORDER) + ' |')
    w('|---|' + '---|' * len(GAUGE_ORDER))
    eff = ('H1', 'T1', 'H2', 'T2')
    best = defaultdict(list)
    for r in pw['results']:
        for j in r['jet ends']:
            for g, p in j['graphs'].items():
                a, b = g.split('->')
                if a in eff or b in eff:
                    best[(r['scaling'], r['gauge'])].append(p)
    for sc in ('soft', 'usoft', 'glauber', 'h(1,2,1)', 'h(2,1,1)'):
        w(f'| {sc} | ' + ' | '.join(fmt(minp(best[(sc, ga)])) for ga in GAUGE_ORDER) + ' |')
    # 5. coverage
    w('\n### Coverage: DPS-type pinch surfaces with a soft line at an effective vertex\n')
    w(f"{cov['surfaces']} saturated labellings in {len(cov['graphs with such surfaces'])} of the 54 graphs; each matched "
      'to a diagram of the class (soft gluon src -> dst).\n')
    w('| graph | soft line at the effective vertex | diagram(s) |')
    w('|---|---|---|')
    for row in cov['rows']:
        soft = ', '.join(f'{a} at {b}' for a, b in row['soft line at the effective vertex'])
        w(f"| {row['graph']} | {soft} | {', '.join(row['diagram (src->dst)'])} |")
    with open(out_path, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('written', out_path)


if __name__ == '__main__':
    main(sys.argv[1])
