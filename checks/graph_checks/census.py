#!/usr/bin/env python3
"""Census of the confirmation checks: the numbers of graphs, regions, surfaces, configurations,
gauges and controls are fixed here. `check()` raises CensusError if any of them changes, either in
the programs that generate them or in the stored results.

Every number is pinned twice where possible: once computed from the generators (graph list, region
keys, configuration lists of items 1 and 2), once read from the stored results. A number found in a
source but not pinned below is an error too, so a new count cannot enter unnoticed.

    python3 census.py          prints the census and exits 1 on any mismatch
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ITEM1 = os.path.join(HERE, 'item1')
ITEM2 = os.path.join(HERE, 'item2')
SCAN = os.path.normpath(os.path.join(HERE, '..', 'pinch_scan'))
for _p in (SCAN, ITEM1, ITEM2):
    if _p in sys.path:
        sys.path.remove(_p)
# item2 before item1 before the scan programs: run_power.py and controls.py exist in more than one
sys.path[1:1] = [ITEM2, ITEM1, SCAN]

import common2             # noqa: E402  (item 2; puts item2 first)
import common as C1        # noqa: E402  (item 1)
import diagrams as DG      # noqa: E402
import graphs as G         # noqa: E402
import power as P          # noqa: E402
import power_loops as PL   # noqa: E402
import power_zz as PZ      # noqa: E402
import rules as RU         # noqa: E402
import run_power as RP     # noqa: E402
import t7_evidence as T7    # noqa: E402

CENSUS = {
    # graphs (scan programs, imported unchanged)
    'graphs': 54,
    'graph names sha256': 'f5a0eb5ab0f9563def1518f42d94b56ebc124902f571866622d61441d18995db',
    'tip graphs': 5,
    'ZZ graphs': 19,
    'ZZ graphs among the 54': 19,
    'graphs with a closed ghost or quark loop': 11,
    'parametrisations with other loop momenta': 16,
    'K modes': 6,
    'L modes': 16,
    'soft-type L modes': 7,
    # item 1: regions and pinch surfaces
    'region keys': 136152,
    'region keys sha256': '852c3ad2fdbf4c458db16f5aa4bd675301612048bcc41d1784cefbcf9ff73479',
    'regions per graph and draw': 1242,
    'regions per parametrisation and draw': 63,
    'labellings tested': 212633,
    'pinch labellings': 4690,
    'saturated pinch labellings': 4702,
    'distinct pinch surfaces': 1254,
    'distinct pinch surfaces of SPS type (bridge)': 1122,
    'distinct pinch surfaces of DPS type (no bridge)': 132,
    'hard paths (graph, path)': 140,
    'item 1 numerator checks': 1436,
    'item 1 equal-mass saturated labellings': 4702,
    'item 1 equal-mass pinch surfaces': 1254,
    'item 1 equal-mass axial hard-path cases': 2394,
    'item 1 equal-mass region keys': 136152,
    'item 1 equal-mass numerator checks': 1436,
    'item 1 numerator checks by process and gauge': {
        'AA axial': 140, 'AA axial2': 140, 'AA feynman': 140, 'AA loop axial': 58, 'AA loop axial2': 58,
        'AA loop feynman': 116, 'HH axial': 140, 'HH axial2': 140, 'HH feynman': 140, 'HH loop axial': 58,
        'HH loop axial2': 58, 'HH loop feynman': 116, 'ZZ axial': 44, 'ZZ axial2': 44, 'ZZ feynman': 44},
    'item 1 gauges': ['axial', 'axial2', 'feynman'],
    'item 1 controls': 4,
    # item 2
    'item 2 graphs scanned': 54,
    'item 2 surfaces with a soft line at an effective vertex': 56,
    'item 2 graphs with such surfaces': 34,
    'item 2 scalings': 5,
    'item 2 gauges (two loops)': ['axial n=p1+p2', 'covariant xi=3', 'feynman', 'light-cone n=(5,3,4,0)'],
    'item 2 configurations': 80,
    'item 2 jet-end records per configuration': 24,
    'item 2 jet-end records': 1920,
    'item 2 graph powers': 7680,
    'item 2 equal-mass configurations': 80,
    'item 2 equal-mass graph powers': 7680,
    'item 2 sector records': 256,
    'item 2 Ward-identity cases': 126,
    'item 2 Ward-identity checks': {
        'W1 transverse': 8, 'W2 cyclic': 8, 'W2 effective vertex': 8, 'W3 QCD vertex': 4, 'W4 Pi D V2 = V2': 48,
        'W5 soft': 96, 'W5 soft, written out': 24, 'W6 collinear k': 96, 'W6 collinear r': 96, 'W7 double': 96,
        'W8 splitting': 4, 'W9 eikonal far end': 16},
    'item 2 controls': 8,
    'ZZ graphs with a gluon at a hard vertex': 0,
    'ZZ Ward-identity checks': {'off shell': 36, 'on shell': 36},
    'ZZ controls': 3,
}


class CensusError(AssertionError):
    pass


def read(path):
    return common2.read_json(path)


def scan_labellings():
    with open(os.path.join(SCAN, 'labellings.json')) as f:
        return json.load(f)


def generated():
    """counts computed from the programs"""
    names = [g.name for g in G.all_graphs()]
    lab = scan_labellings()
    xnames = sorted({e['graph'] for e in lab['graphs with other loop momenta']})
    keys = C1.region_keys(names) + C1.region_keys(xnames, ['dps'], list(P.SOFT_TYPE))
    if len(keys) != len(set(keys)):
        raise CensusError('duplicated region keys')
    zz = [g.name for g in PZ.all_graphs()]
    hard = {'H1', 'H2', 'T1', 'T2', 'a1', 'a2'}
    records = sum(len(RP.routings(E, S)) for S in (1, 2) for E in RP.E_LIST[S])
    sites = {1: len(DG.SUB1), 2: len(DG.SUB2)}
    graph_powers = sum(len(RP.routings(E, S)) * sites[S] for S in (1, 2) for E in RP.E_LIST[S])
    n_conf = len(RP.SCALING_LIST) * 2 * len(RU.GAUGES) * 2
    n_feyn_soft = sum(1 for g in RU.GAUGES if g.kind == 'feynman') * ('soft' in RP.SCALING_LIST) * 2 * 2
    return {
        'graphs': len(names),
        'graph names sha256': C1.sha256_of(sorted(names)),
        'tip graphs': len(G.TIP_GRAPHS),
        'ZZ graphs': len(zz),
        'ZZ graphs among the 54': len(set(zz) & set(names)),
        'graphs with a closed ghost or quark loop': len(PL.loop_graphs()),
        'parametrisations with other loop momenta': len(xnames),
        'K modes': len(P.K_MODES),
        'L modes': len(P.L_MODES),
        'soft-type L modes': len(P.SOFT_TYPE),
        'region keys': len(keys),
        'region keys sha256': C1.sha256_of(sorted(keys)),
        'item 1 equal-mass region keys': len(keys),
        'item 1 equal-mass pinch surfaces': lab['distinct pinch surfaces'],
        'regions per graph and draw': len(C1.region_keys(names[:1])) // len(C1.DRAWS),
        'regions per parametrisation and draw': len(C1.region_keys(xnames[:1], ['dps'], list(P.SOFT_TYPE))) // len(C1.DRAWS),
        'item 1 gauges': sorted(C1.GAUGES),
        'item 2 scalings': len(RP.SCALING_LIST),
        'item 2 gauges (two loops)': sorted(g.name for g in RU.GAUGES),
        'item 2 configurations': n_conf,
        'item 2 equal-mass configurations': n_conf,
        'item 2 equal-mass graph powers': n_conf * graph_powers,
        'item 2 jet-end records per configuration': records,
        'item 2 jet-end records': n_conf * records,
        'item 2 graph powers': n_conf * graph_powers,
        'item 2 sector records': n_feyn_soft * 2 * 2 * len(DG.SECTORS) ** 2,
        'ZZ graphs with a gluon at a hard vertex': sum(1 for g in PZ.all_graphs() if hard & set(g.sites)),
    }


def stored():
    """the same counts read from the stored results"""
    lab = scan_labellings()
    s1 = read(os.path.join(ITEM1, 'results', 'surfaces.json'))
    r1 = read(os.path.join(ITEM1, 'results', 'regions.json'))
    k1 = read(os.path.join(ITEM1, 'results', 'controls.json'))
    cov = read(os.path.join(ITEM2, 'results', 'coverage.json'))
    pw = read(os.path.join(ITEM2, 'results', 'power.json'))
    s1e = T7.read(os.path.join(ITEM1, 'results', 'equal_mass', 'surfaces.json.gz'))
    r1e = T7.read(os.path.join(ITEM1, 'results', 'equal_mass', 'regions.json.gz'))
    pwe = T7.read(os.path.join(ITEM2, 'results', 'equal_mass', 'power.json'))
    if (s1e['x'], s1e['y']) != ('3/5', '2/5') or (r1e['x'], r1e['y']) != ('3/5', '2/5') \
            or (pwe['x'], pwe['y']) != ('3/5', '2/5'):
        raise CensusError('equal-mass stored point is incorrect')
    wd = read(os.path.join(ITEM2, 'results', 'ward.json'))
    k2 = read(os.path.join(ITEM2, 'results', 'controls.json'))
    zw = read(os.path.join(ITEM2, 'results', 'zz_ward.json'))
    for name, obj in (('item 1 surfaces', s1), ('item 1 regions', r1), ('item 2 coverage', cov),
                      ('item 2 power', pw), ('item 2 Ward', wd), ('ZZ Ward', zw),
                      ('equal-mass surfaces', s1e), ('equal-mass regions', r1e),
                      ('equal-mass power', pwe)):
        if obj.get('failures'):
            raise CensusError(f'{name}: stored failures')
    per_graph = list(r1['regions per graph'].values())
    out = {
        'graphs': len(s1['graphs']),
        'graph names sha256': C1.sha256_of(sorted(s1['graphs'])),
        'parametrisations with other loop momenta': len(r1['graphs with other loop momenta']),
        'region keys': r1['counts']['regions'],
        'region keys sha256': r1['region keys sha256'],
        'labellings tested': s1['labellings tested'],
        'pinch labellings': s1['pinch labellings'],
        'saturated pinch labellings': s1['saturated labellings'],
        'distinct pinch surfaces': s1['distinct surfaces'],
        'distinct pinch surfaces of SPS type (bridge)': s1['distinct surfaces with bridge (SPS type)'],
        'distinct pinch surfaces of DPS type (no bridge)': s1['distinct surfaces without bridge (DPS type)'],
        'hard paths (graph, path)': r1['distinct hard paths'],
        'item 1 numerator checks': r1['numerator checks'],
        'item 1 equal-mass saturated labellings': s1e['saturated labellings'],
        'item 1 equal-mass pinch surfaces': s1e['distinct surfaces'],
        'item 1 equal-mass axial hard-path cases':
            s1e['saturated labellings with bridge and a hard line on the path with n.p = 0 at the interior point'],
        'item 1 equal-mass region keys': r1e['counts']['regions'],
        'item 1 equal-mass numerator checks': r1e['numerator checks'],
        'item 1 numerator checks by process and gauge': r1['numerator checks by process and gauge'],
        'item 1 gauges': sorted({n['gauge'] for n in r1['numerators']}),
        'item 1 controls': len(k1['controls']),
        'item 2 graphs scanned': len(cov['graphs']),
        'item 2 surfaces with a soft line at an effective vertex': cov['surfaces'],
        'item 2 graphs with such surfaces': len(cov['graphs with such surfaces']),
        'item 2 scalings': len({r['scaling'] for r in pw['results']}),
        'item 2 gauges (two loops)': sorted({r['gauge'] for r in pw['results']}),
        'item 2 configurations': len(pw['results']),
        'item 2 equal-mass configurations': len(pwe['results']),
        'item 2 equal-mass graph powers': sum(len(j['graphs']) for r in pwe['results'] for j in r['jet ends']),
        'item 2 jet-end records': sum(len(r['jet ends']) for r in pw['results']),
        'item 2 graph powers': sum(len(j['graphs']) for r in pw['results'] for j in r['jet ends']),
        'item 2 sector records': sum(len(r['sectors']) for r in pw['results']),
        'item 2 Ward-identity cases': len(wd['cases']),
        'item 2 Ward-identity checks': wd['checks'],
        'item 2 controls': len(k2['controls']),
        'ZZ Ward-identity checks': zw['checks'],
        'ZZ controls': len(zw['controls']),
    }
    # consistency between files: the scan census, item 1 and item 2 see the same graphs and surfaces
    consistency = [
        ('scan labellings: graphs', lab['graphs'], len(s1['graphs'])),
        ('scan labellings: labellings tested', lab['tested by the programmes'], s1['labellings tested']),
        ('scan labellings: pinch labellings', lab['pinch labellings'], s1['pinch labellings']),
        ('scan labellings: distinct pinch surfaces', lab['distinct pinch surfaces'], s1['distinct surfaces']),
        ('scan labellings: DPS-type surfaces', lab['DPS-type surfaces'], s1['distinct surfaces without bridge (DPS type)']),
        ('item 1 regions: graphs', r1['graphs'], s1['graphs']),
        ('item 2 coverage: graphs', cov['graphs'], s1['graphs']),
        ('item 1 regions: sum over graphs', sum(per_graph), r1['counts']['regions']),
        ('equal-mass surfaces: graph names', s1e['graphs'], s1['graphs']),
        ('equal-mass region keys', r1e['region keys sha256'], r1['region keys sha256']),
        ('equal-mass power: jobs', len(pwe['jobs']), len(pwe['results'])),
        ('item 2 power: jobs', len(pw['jobs']), len(pw['results'])),
    ]
    for label, a, b in consistency:
        if a != b:
            raise CensusError(f'stored results disagree: {label}: {a} != {b}')
    return out


def check(gen=None, sto=None):
    """compares both sources with CENSUS; returns the list of compared keys"""
    gen = generated() if gen is None else gen
    sto = stored() if sto is None else sto
    bad = []
    for src, vals in (('generated', gen), ('stored', sto)):
        for k, v in vals.items():
            if k not in CENSUS:
                bad.append(f'{src}: {k} = {v} is not pinned in CENSUS')
            elif v != CENSUS[k]:
                bad.append(f'{src}: {k} = {v}, census {CENSUS[k]}')
    for k in CENSUS:
        if k not in gen and k not in sto:
            bad.append(f'{k}: in CENSUS but in no source')
    if bad:
        raise CensusError('census changed:\n  ' + '\n  '.join(bad))
    return sorted(CENSUS)


def main():
    gen, sto = generated(), stored()
    for k in CENSUS:
        srcs = ', '.join(s for s, d in (('generated', gen), ('stored', sto)) if k in d)
        v = CENSUS[k]
        print(f'  {k}: {v if not isinstance(v, dict) else sum(v.values())}   [{srcs}]')
    check(gen, sto)
    print('census holds:', len(CENSUS), 'numbers')


if __name__ == '__main__':
    main()
