#!/usr/bin/env python3
"""Negative controls for item 2. Each control changes the colour or Lorentz structure of the
effective vertex, or leaves out a diagram, and must make the corresponding check fail; the control
raises ControlError if the check still passes.

  wrong_colour_contact     the contact H g g g with colour -f^{abc}: (W5) fails
  wrong_lorentz_contact    H g g g with the sign of its third term reversed: (W2) and (W5) fail
  wrong_sign_A3            A g g g with the opposite overall sign: (W2) and (W5) fail
  symmetric_colour         the contact with colour |f^{abc}| (not antisymmetric): (W5) fails
  no_contact               the three-gluon term of the effective vertex dropped: (W5) fails
  no_tip                   the tip diagram dropped: (W5) still holds, (W6) and (W7) fail
  two_loop_no_contact      kb -> {k, r, T1} without the contact (Feynman gauge, H, soft scaling):
                           the sum minus the eikonal far end is leading (P = 0)
  two_loop_wrong_A3        the same sum for A with the opposite sign of A g g g: leading (P = 0)

    python3 controls.py [OUTPUT.json]
"""
import random
import sys
from fractions import Fraction as F

import numpy as np

import common2
import diagrams as DG
import power as P
import rules as RU
import ward as W


class ControlError(AssertionError):
    pass


def _points(seed=7):
    rng = random.Random(seed)
    return W.rnd(rng), W.rnd(rng), W.rnd(rng)


def _soft_identity(model, f, override=None, drop=(), wrong_contact=False, colour_override=None):
    K, r, l = _points()
    g = RU.GAUGES[0]
    if colour_override is not None:
        L = W.far_end_lorentz(model, g, K, r, l, drop)
        if override:
            L.update(override(K, r, l))
        C = W.far_end_colour(f)
        C['c'] = colour_override(f)
        d = f.shape[0]
        Fe = np.zeros((d, d, d, 4, 4, 4), dtype=object)
        for key, Lt in L.items():
            Fe = Fe + np.multiply.outer(C[key], Lt)
    else:
        Fe = W.far_end(model, g, f, K, r, l, drop=drop, wrong_contact=wrong_contact, lorentz_override=override)
    w5 = np.array_equal(W.vcontract(Fe, l, 5), W.R_soft(model, g, f, K, r, l))
    w6 = np.array_equal(W.vcontract(Fe, K, 3), W.R_collinear_k(model, g, f, K, r, l))
    w7 = not np.any(W.vcontract(W.vcontract(Fe, K, 3), r, 3))
    return {'W5': w5, 'W6': w6, 'W7': w7}


def bad_V3H(k1, k2, k3):
    T = RU.V3(k1, k2, k3)
    d3 = RU.add(k3, RU.neg(k1))
    for a in range(4):
        for o in range(4):
            T[a][o][a] -= 2 * RU.ETA[a] * d3[o]            # reverse g^{rho mu}(k3-k1)^nu
    return T


def wrong_colour_contact():
    f = RU.ALGEBRAS['su(2)']
    res = _soft_identity('H', f, wrong_contact=True)
    if res['W5']:
        raise ControlError('W5 holds with the wrong colour of the contact')
    return {'W5': 'fails'}


def wrong_lorentz_contact():
    f = RU.ALGEBRAS['su(2)']
    K, r, l = _points()
    w2 = np.array_equal(W.vcontract(bad_V3H(K, r, l), l, 2), RU.V2H(K, RU.add(r, l)) - RU.V2H(RU.add(K, l), r))
    res = _soft_identity('H', f, override=lambda K, r, l: {'c': bad_V3H(K, r, l)})
    if w2 or res['W5']:
        raise ControlError('W2 or W5 holds with the wrong Lorentz structure of H g g g')
    return {'W2': 'fails', 'W5': 'fails'}


def wrong_sign_A3():
    f = RU.ALGEBRAS['su(2)']
    K, r, l = _points()
    bad = lambda a, b, c: -RU.V3A(a, b, c)
    w2 = np.array_equal(W.vcontract(bad(K, r, l), l, 2), RU.V2A(K, RU.add(r, l)) - RU.V2A(RU.add(K, l), r))
    res = _soft_identity('A', f, override=lambda K, r, l: {'c': bad(K, r, l)})
    if w2 or res['W5']:
        raise ControlError('W2 or W5 holds with the wrong sign of A g g g')
    return {'W2': 'fails', 'W5': 'fails'}


def symmetric_colour():
    f = RU.ALGEBRAS['su(2)']
    res = _soft_identity('H', f, colour_override=lambda f: np.vectorize(abs, otypes=[object])(f))
    if res['W5']:
        raise ControlError('W5 holds with a symmetric colour structure of the contact')
    return {'W5': 'fails'}


def no_contact():
    f = RU.ALGEBRAS['su(2)']
    res = _soft_identity('H', f, drop=('c',))
    if res['W5']:
        raise ControlError('W5 holds without the three-gluon term of the effective vertex')
    return {'W5': 'fails'}


def no_tip():
    f = RU.ALGEBRAS['su(2)']
    res = _soft_identity('H', f, drop=('t',))
    if not res['W5']:
        raise ControlError('W5 should not need the tip (l contracts into a transverse leg)')
    if res['W6'] or res['W7']:
        raise ControlError('W6 or W7 holds without the tip')
    return {'W5': 'holds (as it must)', 'W6': 'fails', 'W7': 'fails'}


def _two_loop(model, sites, effective_override=None):
    co = P.coefficients(random.Random(1000))
    f = RU.ALGEBRAS['su(2)']
    g = RU.GAUGES[0]
    saved = RU.effective
    if effective_override is not None:
        def eff(m, k1, k2, k3=None):
            if k3 is not None:
                return effective_override(m, k1, k2, k3)
            return saved(m, k1, k2)
        RU.effective = eff
    try:
        full = [DG.evaluate(DG.Diagram('kb', F), model, g, 'full', 'soft', co, f) for F in sites]
        eik = [DG.evaluate(DG.Diagram('kb', s, eik1=w), model, g, 'full', 'soft', co, f) for w, s in (('k', 'k'), ('r', 'r'))]
    finally:
        RU.effective = saved
    return DG.power([(1, x) for x in full] + [(-1, x) for x in eik], 'soft')


def two_loop_no_contact():
    p = _two_loop('H', ('k', 'r', 'T1'))
    if not any(v is not None and v < 1 for v in p.values()):
        raise ControlError('the sum without the contact is still suppressed')
    return {'P(sum - eik) without the contact': {str(k): str(v) for k, v in p.items()}}


def two_loop_wrong_A3():
    p = _two_loop('A', DG.SUB1, effective_override=lambda m, a, b, c: -RU.V3A(a, b, c) if m == 'A' else RU.V3(a, b, c))
    if not any(v is not None and v < 1 for v in p.values()):
        raise ControlError('the sum with the wrong sign of A g g g is still suppressed')
    return {'P(sum - eik) with -V3A': {str(k): str(v) for k, v in p.items()}}


CONTROLS = {'wrong_colour_contact': wrong_colour_contact, 'wrong_lorentz_contact': wrong_lorentz_contact,
            'wrong_sign_A3': wrong_sign_A3, 'symmetric_colour': symmetric_colour, 'no_contact': no_contact,
            'no_tip': no_tip, 'two_loop_no_contact': two_loop_no_contact, 'two_loop_wrong_A3': two_loop_wrong_A3}


def main(out_path=None):
    out = {}
    for name, fn in CONTROLS.items():
        out[name] = fn()
        print(f'{name}: fails as required  {out[name]}')
    if out_path:
        print('sha256', common2.write_json(out_path, {'controls': out}))
    return out


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else None)
