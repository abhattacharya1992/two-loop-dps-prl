#!/usr/bin/env python3
"""Item 2, two-loop integrands: exact powers graph by graph, Grammer-Yennie split, sums, gauges.

For each coefficient draw (0, 1), gauge (rules.GAUGES: Feynman, covariant xi = 3, axial n = p1 + p2,
light-cone n = (5,3,4,0)), model (H, A) and scaling of the soft gluon (soft, ultrasoft, Glauber,
the hybrids (1,2,1), (2,1,1)):

  far end S1 = {k, r, H1, T1}, jet ends E in {kb, rb, H2, T2, leg1, leg2, a1, a2};
  far end S2 = {kb, rb, H2, T2}, jet ends E in {k, r, H1, T1, leg1, leg2, a1, a2}:
    P of every graph E -> F;  P of sum_F, of the eikonal far end eik (diagrams.Diagram with eik1/eik2)
    and of sum_F - eik;
    for an eikonal jet end (a line or an incoming gluon): the K and G parts of every graph, with the
    exact checks K + G = full (graph by graph), sum_F K = R-term (the remainder of the soft Ward
    identity, diagrams 'RT'), K part of eik = 0; P of sum_F K, of the two terms R_k, R_r of the
    remainder, and of sum_F G - eik_G;
    for a jet end at a splitting (leg or a): also the second routing (the other daughter absorbs the
    soft momentum); in the routing where the soft momentum flows through a far-end daughter, which is
    then off its DPS shell, the effective-vertex attachments (contact + tip) are required to be
    suppressed and every graph except the attachment to that daughter itself;
  double sum over E in S2 and F in S1 minus the eikonal far ends on both subsystems;
  Feynman gauge, soft scaling: the polarisation sectors (diagrams.SECTORS) of the two upstream lines
    of the far end, for E = kb, rb (far end S1) and E = k, r (far end S2).

Colour: su(2) structure constants (the colour factors of every graph are recorded; tests repeat a
subset with so(5)).

    python3 run_power.py OUTPUT.json [NPROC]
"""
import itertools
from fractions import Fraction
import random
import sys
import time
from multiprocessing import Pool

import common2
import diagrams as DG
import power as P
import rules as RU

E_LIST = {1: ['kb', 'rb', 'H2', 'T2', 'leg1', 'leg2', 'a1', 'a2'], 2: ['k', 'r', 'H1', 'T1', 'leg1', 'leg2', 'a1', 'a2']}
SCALING_LIST = ['soft', 'usoft', 'glauber', 'h(1,2,1)', 'h(2,1,1)']
ALGEBRA = 'su(2)'


def pstr(p):
    return {str(k): (None if v is None else str(v)) for k, v in p.items()}


def far_sites(S):
    return DG.SUB1 if S == 1 else DG.SUB2


def eik_kw(S, w):
    return {'eik1': w} if S == 1 else {'eik2': w}


def routings(E, S):
    """[(label, cplus, cminus)]; None: default"""
    if E in DG.SPLIT1:
        return [('default', None, 0), ('other daughter', None, -1)]
    if E in DG.SPLIT2:
        sig = 1 if S == 1 else 0
        return [('default', None, 0), ('other daughter', -sig + 1, 0)]
    return [('default', None, 0)]


def work(job):
    draw, gname, model, scaling = job
    gauge = [g for g in RU.GAUGES if g.name == gname][0]
    co = P.coefficients(random.Random(1000 + draw))
    f = RU.ALGEBRAS[ALGEBRA]
    ev = lambda d, var='full', cp=None, cm=0, sec=None: DG.evaluate(d, model, gauge, var, scaling, co, f, cp, cm, sec)
    pw = lambda items: pstr(DG.power(items, scaling))
    out = {'draw': draw, 'gauge': gname, 'model': model, 'scaling': scaling, 'jet ends': [], 'double': None, 'sectors': []}
    full_cache = {}
    for S in (1, 2):
        sites = far_sites(S)  # noqa
        for E in E_LIST[S]:
            for rname, cp, cm in routings(E, S):
                rec = {'far end': f'S{S}', 'E': E, 'routing': rname}
                full = {F: ev(DG.Diagram(E, F), 'full', cp, cm) for F in sites}
                if rname == 'default':
                    full_cache[(E, S)] = full
                eik = [ev(DG.Diagram(E, site, **eik_kw(S, w)), 'full', cp, cm) for w, site in (('k', sites[0]), ('r', sites[1]))]
                rec['graphs'] = {f'{E}->{F}': pw([(1, full[F])]) for F in sites}
                rec['colour'] = {f'{E}->{F}': full[F]['colour'] for F in sites}
                rec['sum'] = pw([(1, full[F]) for F in sites])
                rec['eik'] = pw([(1, x) for x in eik])
                rec['sum - eik'] = pw([(1, full[F]) for F in sites] + [(-1, x) for x in eik])
                rec['contact + tip'] = pw([(1, full[sites[2]]), (1, full[sites[3]])])
                vecs, _ = DG.region_vectors(DG.Diagram(E, sites[2]), scaling, co, cp, cm)
                ups = ('kup', 'rup') if S == 1 else ('kbup', 'rbup')
                rec['far-end upstream lines at the DPS scaling'] = all(DG.val(RU.dot(vecs[u], vecs[u])) == 2 for u in ups)
                if DG.jet_vector(DG.Diagram(E, sites[0])) is not None:
                    K = {F: ev(DG.Diagram(E, F), 'K', cp, cm) for F in sites}
                    G = {F: ev(DG.Diagram(E, F), 'G', cp, cm) for F in sites}
                    eK = [ev(DG.Diagram(E, site, **eik_kw(S, w)), 'K', cp, cm) for w, site in (('k', sites[0]), ('r', sites[1]))]
                    eG = [ev(DG.Diagram(E, site, **eik_kw(S, w)), 'G', cp, cm) for w, site in (('k', sites[0]), ('r', sites[1]))]
                    rec['K+G = full (every graph)'] = all(DG.equal([(1, K[F]), (1, G[F])], [(1, full[F])]) for F in sites)
                    nK = DG.combine([(1, x) for x in eK])[0]
                    rec['K part of eik = 0'] = all(v.is_zero() for v in nK.values())
                    rec['K per graph'] = {f'{E}->{F}': pw([(1, K[F])]) for F in sites}
                    rec['G per graph'] = {f'{E}->{F}': pw([(1, G[F])]) for F in sites}
                    rec['sum K'] = pw([(1, K[F]) for F in sites])
                    rec['sum G - eik G'] = pw([(1, G[F]) for F in sites] + [(-1, x) for x in eG])
                    if True:
                        RT = [ev(DG.Diagram(E, sites[0], rterm='k'), 'K', cp, cm), ev(DG.Diagram(E, sites[1], rterm='r'), 'K', cp, cm)]
                        rec['sum K = R-term'] = DG.equal([(1, K[F]) for F in sites], [(1, x) for x in RT])
                        rec['R-term'] = pw([(1, x) for x in RT])
                        rec['R_k term'] = pw([(1, RT[0])])
                        rec['R_r term'] = pw([(1, RT[1])])
                out['jet ends'].append(rec)
    # double sum: E in S2, F in S1
    items = []
    for E in DG.SUB2:
        for F in DG.SUB1:
            items.append((1, full_cache[(E, 1)][F]))
    eik2 = []
    for wE, Esite in (('k', 'kb'), ('r', 'rb')):
        for wF, Fsite in (('k', 'k'), ('r', 'r')):
            eik2.append((1, ev(DG.Diagram(Esite, Fsite, eik1=wF, eik2=wE))))
    out['double'] = {'sum': pw(items), 'eik x eik': pw(eik2), 'sum - eik x eik': pw(items + [(-s, x) for s, x in eik2])}
    # sectors (Feynman gauge, soft scaling)
    if gauge.kind == 'feynman' and scaling == 'soft':
        for S, Es, lines in ((1, ('kb', 'rb'), ('kup', 'rup')), (2, ('k', 'r'), ('kbup', 'rbup'))):
            sites = far_sites(S)
            for E in Es:
                for s1, s2 in itertools.product(DG.SECTORS, repeat=2):
                    sec = {lines[0]: s1, lines[1]: s2}
                    fe = {F: ev(DG.Diagram(E, F), 'full', None, 0, sec) for F in sites}
                    ek = [ev(DG.Diagram(E, site, **eik_kw(S, w)), 'full', None, 0, sec) for w, site in (('k', sites[0]), ('r', sites[1]))]
                    c_t = DG.combine([(1, fe[sites[2]]), (1, fe[sites[3]])])[0]
                    out['sectors'].append({'far end': f'S{S}', 'E': E, 'sector': [s1, s2],
                                           'graphs': {F: pw([(1, fe[F])]) for F in sites},
                                           'eik': pw([(1, x) for x in ek]),
                                           'contact + tip': pw([(1, fe[sites[2]]), (1, fe[sites[3]])]),
                                           'contact + tip exactly zero': all(v.is_zero() for v in c_t.values()),
                                           'sum - eik': pw([(1, fe[F]) for F in sites] + [(-1, x) for x in ek])})
    return out


def same_jet_daughter(E, far):
    """the far-end line that comes from the same incoming gluon as the jet end E (leg or a)"""
    if E in DG.SPLIT1:
        return 'k' if far == 'S1' else 'kb'
    return 'r' if far == 'S1' else 'rb'


def ge1(p):
    return all(v is None or Fraction(str(v)) >= 1 for v in p.values())


def leading(p):
    return any(v is not None and v == '0' for v in p.values())


def verify(results):
    """the claims; returns a list of failures (empty if all hold)"""
    fails = []
    eff = ('H1', 'T1', 'H2', 'T2')
    for r in results:
        tag = f"draw {r['draw']} {r['gauge']} {r['model']} {r['scaling']}"
        soft = r['scaling'] == 'soft'
        for j in r['jet ends']:
            t = f"{tag} {j['far end']} E={j['E']} ({j['routing']})"
            for k in ('K+G = full (every graph)', 'K part of eik = 0', 'sum K = R-term'):
                if k in j and j[k] is not True:
                    fails.append(f'{t}: {k} fails')
            if soft:
                if j['far-end upstream lines at the DPS scaling']:
                    if not ge1(j['sum - eik']):
                        fails.append(f'{t}: sum - eik not suppressed {j["sum - eik"]}')
                    for k in ('sum K', 'R-term', 'sum G - eik G'):
                        if k in j and not ge1(j[k]):
                            fails.append(f'{t}: {k} not suppressed {j[k]}')
                else:
                    # the soft momentum flows through a far-end daughter (off its DPS shell): the
                    # effective-vertex attachments are suppressed; the only graph allowed to be leading
                    # in non-Feynman gauges is the attachment to that daughter (inside one jet)
                    same = same_jet_daughter(j['E'], j['far end'])
                    if not ge1(j['contact + tip']):
                        fails.append(f'{t}: contact + tip leading although a far-end line is off its DPS shell')
                    if r['gauge'] == 'feynman' and not ge1(j['sum - eik']):
                        fails.append(f'{t}: sum - eik not suppressed in Feynman gauge')
                    for g, p in j['graphs'].items():
                        if (r['gauge'] == 'feynman' or g.split('->')[1] != same) and not ge1(p):
                            fails.append(f'{t}: {g} leading although a far-end line is off its DPS shell')
            else:
                for g, p in j['graphs'].items():
                    a, b = g.split('->')
                    if (a in eff or b in eff) and not ge1(p):
                        fails.append(f'{t}: {g} leading at the scaling {r["scaling"]}')
            if r['gauge'].startswith(('axial', 'light-cone')):
                for g, p in j['graphs'].items():
                    a, b = g.split('->')
                    if (a in eff or b in eff) and not ge1(p):
                        fails.append(f'{t}: {g} leading in an axial gauge')
        if soft and not ge1(r['double']['sum - eik x eik']):
            fails.append(f"{tag}: double sum - eik x eik not suppressed {r['double']}")
        for s in r['sectors']:
            t = f"{tag} {s['far end']} E={s['E']} sector {s['sector']}"
            if s['sector'] == ['S', 'S'] and not s['contact + tip exactly zero']:
                fails.append(f'{t}: contact + tip not zero in the (S, S) sector')
            if 'Sbar' in s['sector'] or 'T' in s['sector']:
                for g, p in s['graphs'].items():
                    if not ge1(p):
                        fails.append(f'{t}: graph {g} leading in a sector with Sbar or T')
            if s['sector'] == ['perp', 'perp']:
                for g in (('H1', 'T1') if s['far end'] == 'S1' else ('H2', 'T2')):
                    if not ge1(s['graphs'][g]):
                        fails.append(f'{t}: {g} leading in the (perp, perp) sector')
            if not ge1(s['sum - eik']):
                fails.append(f'{t}: sum - eik leading in the sector')
    return fails


def summary(results):
    """leading single graphs (P = 0 in some helicity) with a soft line at an effective vertex"""
    out = {}
    eff = ('H1', 'T1', 'H2', 'T2')
    for r in results:
        for j in r['jet ends']:
            if j['routing'] != 'default':
                continue
            for g, p in j['graphs'].items():
                a, b = g.split('->')
                if (a in eff or b in eff) and leading(p):
                    key = f"{r['gauge']} | {r['scaling']}"
                    out.setdefault(key, set()).add(f"{r['model']} {g}")
    return {k: sorted(v) for k, v in sorted(out.items())}


def reverify(path):
    """recompute failures and summary of a stored result file with the current verify()"""
    obj = common2.read_json(path)
    obj['failures'] = verify(obj['results'])
    obj['leading single graphs with a soft line at an effective vertex'] = summary(obj['results'])
    digest = common2.write_json(path, obj)
    print(len(obj['results']), 'configurations (reverified);', len(obj['failures']), 'failures')
    for f in obj['failures'][:20]:
        print('  FAIL', f)
    for k, v in obj['leading single graphs with a soft line at an effective vertex'].items():
        print(' ', k, ':', ', '.join(v))
    print('sha256', digest)
    if obj['failures']:
        raise SystemExit(1)
    return obj


def main(out_path, nproc=2):
    t0 = time.time()
    jobs = [(d, g.name, m, s) for s in SCALING_LIST for d in (0, 1) for g in RU.GAUGES for m in ('H', 'A')]
    with Pool(nproc) as pool:
        results = pool.map(work, jobs, chunksize=1)
    fails = verify(results)
    out = {'what': 'item 2: exact powers of the two-loop integrands with a soft gluon at the effective vertices',
           'jobs': [list(j) for j in jobs], 'colour algebra': ALGEBRA,
           'leading single graphs with a soft line at an effective vertex': summary(results),
           'results': results, 'failures': fails}
    digest = common2.write_json(out_path, out)
    print(len(results), 'configurations;', len(fails), 'failures')
    for f in fails[:20]:
        print('  FAIL', f)
    for k, v in out['leading single graphs with a soft line at an effective vertex'].items():
        print(' ', k, ':', ', '.join(v))
    print('sha256', digest, 'seconds', round(time.time() - t0, 1))
    if fails:
        raise SystemExit(1)
    return out


if __name__ == '__main__':
    if sys.argv[1] == '--reverify':
        reverify(sys.argv[2])
    else:
        main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 2)
