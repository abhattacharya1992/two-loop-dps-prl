#!/usr/bin/env python3
"""Negative controls for item 1. Each control runs the item-1 test on a configuration where it must
fail, and returns a record only if it does fail; it raises ControlError if the test passes.

  dps_region          a genuine DPS region (graph k|r: the additional gluon is a hard correction
                      inside subprocess 1; K at the DPS scaling, L hard): no path of hard lines
                      from H2 to H1 exists (NoHardPath); the stored routing fails the routing test
                      (a collinear line carries p3); q enters the squared momentum of a collinear
                      line at leading power in t, and every one of the nine shifted routings
                      still carries net p3 flux +1 across non-hard lines.
  collinear_routing   a single-scattering pinch region (graph H1|H2, K at the DPS scaling, L hard,
                      routing (1, 1, 1): k, kb, ell hard, r, rb collinear to p2): the stored
                      routing sends p3 through the collinear line r and fails the routing test,
                      while the routing through hard lines passes.
  fake_bridge         the DPS region of dps_region with collinear lines relabelled hard (the first
                      one or two that create a 'bridge'): the graph part accepts it, the momentum
                      part must reject it (a relabelled line is on shell at t = 0).
  not_polynomial      the finite-difference test on 1/(p^2) of a line of the path, which is
                      analytic but not polynomial in q: must raise.

    python3 controls.py [OUTPUT.json]
"""
import itertools
import random
import sys
from fractions import Fraction as F

import common as C
import bridge as B
import regions as R

P = C.P
G = C.G


class ControlError(AssertionError):
    pass


def _setup(name, kmode, lmode, cp=0, cm=0, ct=0, draw=0):
    g = G.from_name(name)
    co = P.coefficients(random.Random(1000 + draw))
    lab, surf = P.surface(g, kmode, lmode, cp, cm, co, cperp=ct)
    base = R.bases(kmode, lmode, cp, cm, co, ct)
    orig = R.line_vectors(g, g.mom, base)
    orig1 = {n: R.vsub_s1(v) for n, v in orig.items()}
    return g, lab, surf, base, orig, orig1


def first_dps_row():
    """the first DPS-type pinch region of k|r with K = dps, L = hard (deterministic order)"""
    g = G.from_name('k|r')
    co = P.coefficients(random.Random(1000))
    for cp, cm, ct in P.routings('dps', 'hard'):
        lab, surf = P.surface(g, 'dps', 'hard', cp, cm, co, cperp=ct)
        if surf['pinch'] and surf['kind'] == 'DPS':
            return cp, cm, ct
    raise ControlError('k|r has no DPS-type region with K = dps, L = hard')


def dps_region():
    cp, cm, ct = first_dps_row()
    g, lab, surf, base, orig, orig1 = _setup('k|r', 'dps', 'hard', cp, cm, ct)
    out = {'region': f'k|r/0/dps/hard/{cp},{cm},{ct}', 'kind': surf['kind'], 'lines': lab}
    try:
        B.route_through_hard_lines(g, lab)
        raise ControlError('a hard path was found in a DPS region')
    except B.NoHardPath as err:
        out['route through hard lines'] = f'fails: {err}'
    try:
        R.verify_routing(g, lab, g.mom, base, orig1)
        raise ControlError('the stored routing of a DPS region passed the routing test')
    except B.RoutingError as err:
        out['routing test on the stored routing'] = f'fails: {err}'
    cf = B.cut_flux(g, lab)
    lead = {}
    for name in cf['carrying p3']:
        d = P.dot(orig[name], orig[name])
        lc = d.leading_in_t()
        lead[name] = {'valuation in t': d.t_valuation(), 'leading coefficient depends on q': lc.depends_on_s(),
                      'its degree in s': lc.s_degree()}
    if not any(v['leading coefficient depends on q'] for v in lead.values()):
        raise ControlError('q does not enter a collinear denominator at leading power')
    fluxes = {B.cut_flux(g, lab, B.shifted(g, al, be))['flux'] for al in (-1, 0, 1) for be in (-1, 0, 1)}
    if fluxes != {1}:
        raise ControlError(f'flux {fluxes}')
    out.update({'cut': cf['cut'], 'cut lines carrying p3': lead, 'flux in nine routings': sorted(fluxes)})
    return out


def collinear_routing():
    g, lab, surf, base, orig, orig1 = _setup('H1|H2', 'dps', 'hard', 1, 1, 1)
    if not (B.bridge(g, lab) and surf['pinch']):
        raise ControlError('H1|H2/0/dps/hard/1,1,1 is not a single-scattering pinch region')
    rr = B.route_through_hard_lines(g, lab)
    R.verify_routing(g, lab, rr['mom'], R.new_base(base, rr['alpha'], rr['beta']), orig1)   # must pass
    out = {'region': 'H1|H2/0/dps/hard/1,1,1', 'lines': lab, 'route through hard lines': rr['path'],
           'shift': [rr['alpha'], rr['beta']]}
    if not g.mom['r'].get('Q1') or lab['r'] == 'H':
        raise ControlError('the stored routing does not send p3 through the collinear line r')
    try:
        R.verify_routing(g, lab, g.mom, base, orig1)
        raise ControlError('p3 through the collinear line r passed the routing test')
    except B.RoutingError as err:
        out['stored routing (p3 through r)'] = f'fails: {err}'
    d = P.dot(orig['r'], orig['r'])
    out['r: valuation in t, leading coefficient depends on q'] = [d.t_valuation(), d.leading_in_t().depends_on_s()]
    return out


def fake_bridge():
    cp, cm, ct = first_dps_row()
    g, lab, surf, base, orig, orig1 = _setup('k|r', 'dps', 'hard', cp, cm, ct)
    nonhard = [e[0] for e in g.edges if lab[e[0]] != 'H']
    for victim in [(a,) for a in nonhard] + list(itertools.combinations(nonhard, 2)):
        fake = dict(lab)
        for v in victim:
            fake[v] = 'H'
        if B.bridge(g, fake):
            break
    else:
        raise ControlError('no relabelling of one or two lines creates a bridge')
    rr = B.route_through_hard_lines(g, fake)                 # the graph part cannot know
    try:
        R.verify_routing(g, fake, rr['mom'], R.new_base(base, rr['alpha'], rr['beta']), orig1)
        raise ControlError('a collinear line relabelled hard passed the momentum test')
    except B.RoutingError as err:
        return {'region': f'k|r/0/dps/hard/{cp},{cm},{ct}', 'relabelled': list(victim), 'path': rr['path'],
                'momentum test': f'fails: {err}'}


def not_polynomial():
    g, lab, surf, base, orig, orig1 = _setup('H1|H2', 'dps', 'hard')
    rr = B.route_through_hard_lines(g, lab)
    nb = R.new_base(base, rr['alpha'], rr['beta'])
    line = rr['path'][0].split(':')[0]
    vec = R.line_vectors(g, rr['mom'], nb)[line]
    d = P.dot(vec, vec)
    m = 6
    vals = [[1 / d.value(R.T0, sj)] for sj in range(m + 2)]
    try:
        R.finite_difference_degree(vals, m)
        raise ControlError('1/p^2 of a line of the path passed as a polynomial')
    except ArithmeticError as err:
        if isinstance(err, ControlError):
            raise
        return {'line': line, 'finite difference of order 7 of 1/p^2': 'nonzero', 'p^2 at t=0': str(d.t_coefficient(0))}


CONTROLS = {'dps_region': dps_region, 'collinear_routing': collinear_routing, 'fake_bridge': fake_bridge,
            'not_polynomial': not_polynomial}


def main(out_path=None):
    out = {}
    for name, fn in CONTROLS.items():
        out[name] = fn()
        print(f'{name}: fails as required')
    if out_path:
        digest = C.write_json(out_path, {'controls': out})
        print('sha256', digest)
    return out


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else None)
