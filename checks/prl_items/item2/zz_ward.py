#!/usr/bin/env python3
"""ZZ analogue of the item-2 Ward identity, at tree level, in exact Gaussian-rational arithmetic.

In g g -> Z Z the hard vertices H1, H2 are Z couplings on the quark loop. They carry no colour, so
no gluon couples to them: there is no contact term and no tip. A soft gluon at the far end
{k, r, H1} attaches only to the quark lines k and r. With the reduced rules (common phases
dropped) and the fermion flow of power_zz.py (along k into H1, out along r):

    F_k^rho = Gamma S(k + l) gamma^rho t^a,      F_r^rho = gamma^rho S(-(r + l)) Gamma t^a,

    Gamma = gamma^mu (v - a gamma5),   S(p) = pslash / p^2.

Since lslash = (kslash + lslash) - kslash = (rslash + lslash) - rslash,

    l_rho (F_k + F_r)^rho = - [ Gamma S(k + l) kslash + rslash S(-(r + l)) Gamma ] t^a     (exact),

for off-shell k, r. The right side vanishes on the spinors of on-shell quarks, because kslash kslash
= k^2 = 0. No gluon propagator enters, so the identity holds in every gauge.

Checked here at random rational momenta, for every Lorentz index mu of the Z vertex, with the
Clifford algebra verified first. Three controls must fail: an octet colour factor on the r line
(-t^a), a fictitious contact term gamma^rho gamma^mu, and the wrong sign of the momentum in S(r + l).

    python3 zz_ward.py results/zz_ward.json
"""
import random
import sys
from fractions import Fraction as F

import common2
from lagrangian import GQ, I

METRIC = (1, -1, -1, -1)
ZERO, ONE = GQ(0), GQ(1)


def mat(rows):
    return [[x if isinstance(x, GQ) else GQ(x) for x in row] for row in rows]


def mzero():
    return [[ZERO] * 4 for _ in range(4)]


def mid():
    return [[ONE if i == j else ZERO for j in range(4)] for i in range(4)]


def madd(*ms):
    out = mzero()
    for m in ms:
        out = [[out[i][j] + m[i][j] for j in range(4)] for i in range(4)]
    return out


def mscale(c, m):
    c = c if isinstance(c, GQ) else GQ(c)
    return [[c * m[i][j] for j in range(4)] for i in range(4)]


def mmul(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = [[sum((out[i][k] * m[k][j] for k in range(4)), ZERO) for j in range(4)] for i in range(4)]
    return out


def meq(a, b):
    return all(a[i][j] == b[i][j] for i in range(4) for j in range(4))


def is_zero(m):
    return all(m[i][j] == ZERO for i in range(4) for j in range(4))


# Dirac matrices in the Weyl basis: gamma^0 = [[0, 1], [1, 0]], gamma^i = [[0, sigma^i], [-sigma^i, 0]]
SIGMA = [((0, 1), (1, 0)), ((0, -I), (I, 0)), ((1, 0), (0, -1))]


def _block(s, sign):
    m = mzero()
    for i in range(2):
        for j in range(2):
            x = s[i][j] if isinstance(s[i][j], GQ) else GQ(s[i][j])
            m[i][j + 2] = x
            m[i + 2][j] = x * sign
    return m


GAMMA = [_block(((1, 0), (0, 1)), 1)] + [_block(s, -1) for s in SIGMA]
GAMMA5 = mmul(mscale(I, GAMMA[0]), GAMMA[1], GAMMA[2], GAMMA[3])


def clifford():
    """{gamma^mu, gamma^nu} = 2 g^{mu nu}, {gamma^mu, gamma5} = 0, gamma5^2 = 1, gamma5 = diag(-1,-1,1,1)"""
    for m in range(4):
        for n in range(4):
            ac = madd(mmul(GAMMA[m], GAMMA[n]), mmul(GAMMA[n], GAMMA[m]))
            if not meq(ac, mscale(2 * METRIC[m] if m == n else 0, mid())):
                return False
        if not is_zero(madd(mmul(GAMMA[m], GAMMA5), mmul(GAMMA5, GAMMA[m]))):
            return False
    diag = mat([[-1 if i == j and i < 2 else (1 if i == j else 0) for j in range(4)] for i in range(4)])
    return meq(mmul(GAMMA5, GAMMA5), mid()) and meq(GAMMA5, diag)


def dot(p, q):
    return sum(METRIC[m] * p[m] * q[m] for m in range(4))


def slash(p):
    """gamma^mu p_mu = p^0 gamma^0 - p^i gamma^i"""
    return madd(*[mscale(METRIC[m] * p[m], GAMMA[m]) for m in range(4)])


def prop(p):
    """S(p) = pslash / p^2 (reduced rule, the factor i dropped)"""
    p2 = dot(p, p)
    if p2 == 0:
        raise ZeroDivisionError('on-shell propagator')
    return mscale(F(1) / p2, slash(p))


def vec(rng, lo=-9, hi=9):
    return [F(rng.randint(lo, hi), rng.randint(1, 7)) for _ in range(4)]


def lightlike(rng):
    """t (1 + u^2 + w^2, 2u, 2w, 1 - u^2 - w^2), exactly on shell"""
    t, u, w = (F(rng.randint(1, 9), rng.randint(1, 5)) for _ in range(3))
    return [t * (1 + u * u + w * w), t * 2 * u, t * 2 * w, t * (1 - u * u - w * w)]


def plus(*ps):
    return [sum((p[m] for p in ps), F(0)) for m in range(4)]


def neg(p):
    return [-x for x in p]


def z_vertex(mu, v, a):
    return mmul(GAMMA[mu], madd(mscale(v, mid()), mscale(-a, GAMMA5)))


def far_end(mu, v, a, k, r, l, variant=None):
    """l_rho (F_k + F_r)^rho with the colour factor t^a stripped; variants are the controls"""
    G = z_vertex(mu, v, a)
    ls = slash(l)
    Sr = prop(plus(r, l)) if variant == 'wrong propagator sign' else prop(neg(plus(r, l)))
    Fk = mmul(G, prop(plus(k, l)), ls)
    Fr = mmul(ls, Sr, G)
    if variant == 'octet colour':
        Fr = mscale(-1, Fr)
    out = madd(Fk, Fr)
    if variant == 'contact term':
        out = madd(out, mmul(ls, GAMMA[mu]))
    return out


def remainder(mu, v, a, k, r, l):
    G = z_vertex(mu, v, a)
    return mscale(-1, madd(mmul(G, prop(plus(k, l)), slash(k)), mmul(slash(r), prop(neg(plus(r, l))), G)))


def check(seed, samples=3):
    """the identity off shell, and the vanishing of the remainder on on-shell spinors"""
    rng = random.Random(seed)
    n_off = n_on = 0
    for _ in range(samples):
        k, r, l = vec(rng), vec(rng), vec(rng)
        v, a = F(rng.randint(-5, 5), rng.randint(1, 4)), F(rng.randint(1, 5), rng.randint(1, 4))
        for mu in range(4):
            if not meq(far_end(mu, v, a, k, r, l), remainder(mu, v, a, k, r, l)):
                raise ArithmeticError(f'ZZ Ward identity fails at seed {seed}, mu = {mu}')
            n_off += 1
        k0, r0 = lightlike(rng), lightlike(rng)
        for mu in range(4):
            G = z_vertex(mu, v, a)
            rk = mmul(G, prop(plus(k0, l)), slash(k0))
            rr = mmul(slash(r0), prop(neg(plus(r0, l))), G)
            # u(k0) lies in the image of k0slash (k0slash^2 = 0), and vbar(r0) in the left image of r0slash
            if not (is_zero(mmul(rk, slash(k0))) and is_zero(mmul(slash(r0), rr))):
                raise ArithmeticError(f'ZZ remainder does not vanish on shell at seed {seed}, mu = {mu}')
            if is_zero(rk) or is_zero(rr):
                raise ArithmeticError('remainder identically zero: the on-shell test is empty')
            n_on += 1
    return {'off shell': n_off, 'on shell': n_on}


CONTROLS = ('octet colour', 'contact term', 'wrong propagator sign')


def control(variant, seed=7):
    """returns 'fails' when the identity is violated at the first sample, as it must be"""
    rng = random.Random(seed)
    k, r, l = vec(rng), vec(rng), vec(rng)
    v, a = F(2, 3), F(5, 4)
    for mu in range(4):
        if not meq(far_end(mu, v, a, k, r, l, variant), remainder(mu, v, a, k, r, l)):
            return 'fails'
    return 'holds'


def main(out_path, seeds=(11, 12, 13)):
    if not clifford():
        raise ArithmeticError('Clifford algebra')
    counts = {'off shell': 0, 'on shell': 0}
    for s in seeds:
        c = check(s)
        for key in counts:
            counts[key] += c[key]
    ctrl = {v: control(v) for v in CONTROLS}
    fails = [f'control {v} does not fail' for v, o in ctrl.items() if o != 'fails']
    out = {'what': 'ZZ: tree-level Ward identity of a soft gluon at the Z vertex (quark lines k, r), exact',
           'Clifford algebra': True, 'seeds': list(seeds), 'checks': counts, 'controls': ctrl, 'failures': fails}
    digest = common2.write_json(out_path, out)
    print('Clifford algebra: True')
    print('ZZ Ward identity:', counts['off shell'], 'exact off-shell checks;', counts['on shell'], 'on-shell remainder checks')
    for v, o in ctrl.items():
        print(f'  control {v}: {o}')
    print('sha256', digest)
    if fails:
        raise SystemExit(1)
    return out


if __name__ == '__main__':
    main(sys.argv[1])
