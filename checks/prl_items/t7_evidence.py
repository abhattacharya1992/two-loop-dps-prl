#!/usr/bin/env python3
"""Check stored DPS calculations at the original and equal-mass momentum fractions.

This compares the exact stored data. It is not a proof of completeness of
momentum regions, rapidity subtraction, or the integrated two-loop amplitude.
"""
import gzip
import hashlib
import json
from pathlib import Path
from fractions import Fraction

HERE = Path(__file__).resolve().parent
OLD_POINT = ('3/7', '2/5')
EQUAL_MASS_POINT = ('3/5', '2/5')


def read(path):
    """Read and validate a result file with the checks' canonical SHA-256."""
    open_file = gzip.open if str(path).endswith('.gz') else open
    with open_file(path, 'rt', encoding='utf-8') as src:
        data = json.load(src)
    content = {k: v for k, v in data.items() if k != 'sha256'}
    checksum = hashlib.sha256(json.dumps(
        content, sort_keys=True, separators=(',', ':')
    ).encode()).hexdigest()
    if data.get('sha256') != checksum:
        raise ValueError(f'{path}: missing or invalid SHA-256')
    if content.get('failures') != []:
        raise AssertionError(f'{path}: calculation reported failures')
    return data


def files(root=HERE):
    root = Path(root)
    paths = {
        'old_surfaces': root / 'item1/results/surfaces.json',
        'old_regions': root / 'item1/results/regions.json',
        'equal_surfaces': root / 'item1/results/equal_mass/surfaces.json.gz',
        'equal_regions': root / 'item1/results/equal_mass/regions.json.gz',
        'old_power': root / 'item2/results/power.json',
        'equal_power': root / 'item2/results/equal_mass/power.json',
    }
    return {name: read(path) for name, path in paths.items()}


def check_points(data):
    old_s, old_r = data['old_surfaces'], data['old_regions']
    new_s, new_r = data['equal_surfaces'], data['equal_regions']
    old_p, new_p = data['old_power'], data['equal_power']
    assert (old_r['x'], old_r['y']) == OLD_POINT
    assert (new_s['x'], new_s['y']) == EQUAL_MASS_POINT
    assert (new_r['x'], new_r['y']) == EQUAL_MASS_POINT
    assert (new_p['x'], new_p['y']) == EQUAL_MASS_POINT
    assert (old_s['x'], old_s['y']) == OLD_POINT
    assert (old_s['distinct surfaces'], new_s['distinct surfaces']) == (1254, 1254)
    assert (old_s['distinct surfaces with bridge (SPS type)'],
            new_s['distinct surfaces with bridge (SPS type)']) == (1122, 1122)
    assert (old_s['distinct surfaces without bridge (DPS type)'],
            new_s['distinct surfaces without bridge (DPS type)']) == (132, 132)
    assert new_s['saturated labellings with bridge and a hard line on the path with n.p = 0 at the interior point'] == 2394
    assert new_r['counts']['regions'] == old_r['counts']['regions'] == 136152
    assert new_r['distinct hard paths'] == old_r['distinct hard paths'] == 140
    assert new_r['numerator checks'] == old_r['numerator checks'] == 1436
    assert len(old_p['results']) == len(new_p['results']) == 80


def check_item1(data):
    a, b = data['old_surfaces'], data['equal_surfaces']
    assert a['surfaces'] == b['surfaces'], 'pinch surfaces changed'
    assert a['per graph'] == b['per graph'], 'per-graph pinch counts changed'
    assert a['raw versus saturated bridge'] == b['raw versus saturated bridge']
    a, b = data['old_regions'], data['equal_regions']
    for key in ('graphs', 'graphs with other loop momenta', 'region keys sha256',
                'regions per graph', 'distinct hard paths',
                'hard paths (graph, path of p3 from H2 to H1, regions)',
                'numerator checks', 'numerator checks by process and gauge',
                'numerator degree in q: distribution', 'numerators'):
        assert a[key] == b[key], f'item 1 differs: {key}'
    axial = {
        'bridge: a hard line off the path with n.p = 0 at t = 0',
        'bridge: a line of the path with n.p = 0 at t = 0',
        'bridge: n.p of a line of the path of order t^2',
    }
    other_counts = set(a['counts']) | set(b['counts'])
    for k in other_counts - axial:
        assert a['counts'].get(k, 0) == b['counts'].get(k, 0), f'item 1 count differs: {k}'
    assert a['counts']['bridge: a line of the path with n.p = 0 at t = 0'] == 140
    assert b['counts']['bridge: a line of the path with n.p = 0 at t = 0'] == 13254


def without_timing(record):
    # The equal-mass run records measured seconds, not integrand data.
    return {k: v for k, v in record.items() if k != 'seconds'}


def check_item2(data):
    a, b = data['old_power'], data['equal_power']
    assert a['jobs'] == b['jobs']
    assert a['colour algebra'] == b['colour algebra']
    assert (a['leading single graphs with a soft line at an effective vertex'] ==
            b['leading single graphs with a soft line at an effective vertex'])
    for i, (r, s) in enumerate(zip(a['results'], b['results'])):
        assert without_timing(r) == without_timing(s), f'item 2 differs in configuration {i}'


def p_ge_one(powers):
    return all(value is None or Fraction(str(value)) >= 1
               for value in powers.values())


def check_feynman_suppression(results):
    records = 0
    graph_checks = 0
    for result in results:
        if result['gauge'] != 'feynman' or result['scaling'] != 'soft':
            continue
        for jet in result['jet ends']:
            if jet['far-end upstream lines at the DPS scaling']:
                continue
            records += 1
            assert p_ge_one(jet['sum - eik']), 'Feynman sum minus eikonal is leading'
            for name, power in jet['graphs'].items():
                graph_checks += 1
                assert p_ge_one(power), f'Feynman graph is leading: {name}'
    assert (records, graph_checks) == (32, 128), (records, graph_checks)
    return records, graph_checks


def check(root=HERE):
    evidence = files(root)
    check_points(evidence)
    check_item1(evidence)
    check_item2(evidence)
    for name in ('old_power', 'equal_power'):
        check_feynman_suppression(evidence[name]['results'])
    return evidence


if __name__ == '__main__':
    check()
    print('T7 evidence: original and equal-mass results agree; stronger Feynman checks pass')
