#!/usr/bin/env python3
"""All regions of all box-plus-one-gluon graphs, two coefficient draws, one gauge.

    python3 run_power.py hh|aa|zz|hhloops|aaloops|hhx|aax|zzx feynman|axial|axial2 OUTPUT.json

hh, aa: gluon graphs with the effective vertices of H G G or A G Gdual; hhloops, aaloops: the same
graphs with their closed gluon loop replaced by a ghost loop (covariant gauge only) or a massless
quark loop; zz: one massless quark loop with both Z bosons. hhx, aax, zzx: the graphs with the other
loop momenta listed in labellings.json (a soft box line), scalings K = dps and L soft-type only.
"""
import functools
import json
import random
import sys
import time
from multiprocessing import Pool

import power as P
import power_loops as PL
import power_zz as Z
from graphs import all_graphs, from_name

PROCESS, GNAME = sys.argv[1], sys.argv[2]
GAUGE = {'feynman': None, 'axial': P.AXIAL_N, 'axial2': P.AXIAL_M}[GNAME]


MODEL = 'A' if PROCESS.startswith('aa') else 'H'


def work(name):
    base, _, tag = name.partition('#')
    g = from_name(base)
    kmodes = ['dps'] if PROCESS.endswith('x') else list(P.K_MODES)
    lmodes = list(P.SOFT_TYPE) if PROCESS.endswith('x') else list(P.L_MODES)
    if tag:                                              # closed ghost or quark loop
        num = PL.numerator_function(tag[:-1], 1 if tag[-1] == '+' else -1, MODEL)
        gluons = PL.outer_gluons(g)
    else:
        num = functools.partial(P.numerators, model=MODEL)
        gluons = None
    rows = []
    for draw in range(2):
        co = P.coefficients(random.Random(1000 + draw))
        for kmode in kmodes:
            for lmode in lmodes:
                for cp, cm, ct in P.routings(kmode, lmode):
                    if not PROCESS.startswith('zz'):
                        out = P.region(g, kmode, lmode, cp, cm, co, gauge=GAUGE, cperp=ct, num=num, gluons=gluons)
                    else:
                        out = Z.region(g, kmode, lmode, cp, cm, co, gauge=GAUGE, cperp=ct)
                    if 'accidental' in out:
                        rows.append({'graph': name, 'draw': draw, 'K': kmode, 'L': lmode, 'c': [cp, cm, ct], 'accidental': out['accidental']})
                        continue
                    if 'P' not in out:
                        continue
                    _, surf = P.surface(g, kmode, lmode, cp, cm, co, cperp=ct)
                    fl = {}
                    if surf['pinch'] and any(p is not None and p <= 0 for p in out['P'].values()):
                        numer = Z.integrand if PROCESS.startswith('zz') else functools.partial(P.integrand, num=num, gluons=gluons)
                        fl = P.flags(g, kmode, lmode, cp, cm, co, GAUGE, cperp=ct, numer=numer)
                    rows.append({'graph': name, 'draw': draw, 'K': kmode, 'L': lmode, 'c': [cp, cm, ct],
                                 'lower': str(out['lower bound']),
                                 'P': {str(k): (None if v is None else str(v)) for k, v in out['P'].items()},
                                 'denominators': out['denominators'],
                                 'pinch': surf['pinch'], 'kind': surf['kind'], 'lines': surf['lines'],
                                 'signature': surf['signature'], 'soft': surf['soft'], 'hard': surf['hard'],
                                 'blobs': surf['blobs'], 'flags': fl})
    return rows


if __name__ == '__main__':
    t0 = time.time()
    if PROCESS in ('hh', 'aa'):
        names = [g.name for g in all_graphs()]
    elif PROCESS == 'zz':
        names = [g.name for g in Z.all_graphs()]
    elif PROCESS.endswith('x'):
        with open('labellings.json') as f:
            names = sorted({e['graph'] for e in json.load(f)['graphs with other loop momenta']})
        if PROCESS == 'zzx':
            names = [n for n in names if all(site in Z.ZZ_SITES for site in n.split('@')[0].split('|'))]
    else:
        names = [f'{g.name}#{tag}' for g in PL.loop_graphs() for tag, _, _ in PL.variants(GAUGE)]
    if len(sys.argv) > 4:
        names = sys.argv[4].split(',')
    with Pool(2) as pool:
        parts = pool.map(work, names, chunksize=1)
    rows = [r for part in parts for r in part if 'accidental' not in r]
    skipped = [r for part in parts for r in part if 'accidental' in r]
    json.dump({'process': PROCESS, 'gauge': GNAME, 'seconds': round(time.time() - t0, 1), 'x': str(P.X0), 'y': str(P.Y0),
               'graphs': names, 'rows': rows, 'skipped': skipped}, open(sys.argv[3], 'w'))
    print(PROCESS, GNAME, len(names), 'graphs,', len(rows), 'regions with a numerator evaluated,', len(skipped),
          'skipped (accidental),', round(time.time() - t0, 1), 's')
