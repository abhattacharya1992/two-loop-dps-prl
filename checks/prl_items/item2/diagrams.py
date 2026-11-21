#!/usr/bin/env python3
"""Two-loop integrands of the DPS box with one soft gluon, exact in the expansion parameter.

Attachment points of the soft gluon (its momentum l flows from 'src' to 'dst'):
  subsystem 1 (S1):  k (on the line k), r (on r), H1 (contact: H g g g at H1), T1 (tip: k and r fuse
                     at a QCD vertex C1 into tip1, and H1 is H g g with tip1 and l)
  subsystem 2 (S2):  kb, rb, H2, T2 (the same for H2 with kb, rb)
  splittings:        leg1 (on the incoming gluon p1), a1 (four-gluon vertex at the splitting of p1),
                     leg2, a2
Upstream momenta: k_up = K (the box momentum), r_up = p3 - K - sigma1 l (sigma1 = +1 if dst is in
S1, -1 if src is in S1), kb_up = p1 - K - [l if src is leg1 or a1], rb_up = p2 - r_up - [l if src is
leg2 or a2]; the lines downstream of an attachment carry the upstream momentum plus the soft momentum
that enters there. The graphs are those of graphs.py with the soft gluon as the new line ell (and
the tip graphs, which graphs.py lists under other names except T1|H2, H1|T2, T1|T2); coverage.py
matches them by isomorphism.

Region: the box at the DPS scaling and l of soft type,
    K  = (x + cplus l^+ + lambda^2 a) p1 + lambda^2 c p2 + lambda k_perp,     l = soft scaling,
    p3 = x p1 + y p2 + lambda q_perp,
with the coefficients of power.coefficients and x, y = 3/7, 2/5; cplus = -sigma1 keeps r_up at the
DPS scaling. Every momentum component is then a polynomial in u = lambda (the soft-type scalings
used here have integer powers of lambda).

An integrand is colour factor x Lorentz numerator / scalar denominator, with the reduced rules of
rules.py; the colour factor of every assignment of the four-gluon colour structures is computed by
explicit contraction (su(2) and so(5)), and the colour-singlet projection of the incoming gluons
is taken (trace over their colours). The Lorentz numerator is a polynomial in u; it is evaluated at
the integers u = 1, ..., M + 2 in exact integer arithmetic and interpolated exactly (M is an upper
bound of its degree; the extra point verifies the bound). The pointwise power of a diagram or of a
sum of diagrams,
    P = measure - val_u(denominator) + val_u(numerator),
is exact (val: lowest power of u with a nonzero coefficient), for each helicity combination of the
incoming gluons as in power.py (nu = 0: N11+N22, N12-N21; |nu| = 2: N11-N22, N12+N21).

Variants: 'soft' = 'full' (the propagator of the gauge), 'K' or 'G' (Grammer-Yennie split at the jet
end src, see soft_numerator); eikonal replacement of the far-end subsystem ('EIK'); the remainder
R of the soft Ward identity as a far-end vertex ('RT').
"""
import itertools
import random
from fractions import Fraction as F
from math import gcd

import numpy as np

import common2  # noqa: F401  (paths)
import power as P
import rules as RU
from poly import Poly

SUB1, SUB2 = ('k', 'r', 'H1', 'T1'), ('kb', 'rb', 'H2', 'T2')
SPLIT1, SPLIT2 = ('leg1', 'a1'), ('leg2', 'a2')
N1, N2 = (1, 0, 0, 1), (1, 0, 0, -1)                    # p1, p2 (light-like)
U = Poly({(1, 0): 1})

SCALINGS = {                                            # powers of lambda of (plus, minus, perp) of l; measure
    'soft': ((1, 1, 1), 4),
    'usoft': ((2, 2, 2), 8),
    'glauber': ((2, 2, 1), 6),
    'h(1,2,1)': ((1, 2, 1), 5),
    'h(2,1,1)': ((2, 1, 1), 5),
}
K_MEASURE = 6                                           # the DPS scaling of K


def sub_of(site):
    if site in SUB1:
        return 1
    if site in SUB2:
        return 2
    return 0


# ---------------------------------------------------------------------------------------------
# topology and momenta
# ---------------------------------------------------------------------------------------------
class Diagram:
    """lines: {label: coefficient dict over K, L, p1, p2, p3}; vertices: [(kind, slots)], slots
    [(label, end)], end in 'h' (line enters), 't' (line leaves), 'ext'"""

    def __init__(self, src, dst, eik1=None, eik2=None, rterm=None):
        same = sub_of(src) and sub_of(src) == sub_of(dst)
        if same and not ({src, dst} & {'H1', 'T1', 'H2', 'T2'}):
            raise ValueError('both ends in one subsystem and no effective vertex')
        if src == dst or dst not in SUB1 + SUB2:
            raise ValueError('dst must be in a subsystem and differ from src')
        if same and (eik1 or eik2 or rterm):
            raise ValueError('no replacement for an exchange inside one subsystem')
        self.src, self.dst, self.same = src, dst, bool(same)
        self.name = f'{src}->{dst}' + (f' eik1:{eik1}' if eik1 else '') + (f' eik2:{eik2}' if eik2 else '') + \
            (f' R:{rterm}' if rterm else '')
        ends = {src, dst}
        sig1 = 0 if same else (1 if sub_of(dst) == 1 else (-1 if sub_of(src) == 1 else 0))
        self.sigma1 = sig1
        L = {}

        def comb(*terms):
            out = {}
            for c, d in terms:
                for k, v in d.items():
                    out[k] = out.get(k, 0) + c * v
            return {k: v for k, v in out.items() if v}
        Kd, Ld = {'K': 1}, {'L': 1}
        L['kup'] = dict(Kd)
        L['rup'] = comb((1, {'p3': 1}), (-1, Kd), (-sig1, Ld))
        L['kbup'] = comb((1, {'p1': 1}), (-1, Kd), (-(1 if src in SPLIT1 else 0), Ld))
        L['rbup'] = comb((1, {'p2': 1}), (-1, L['rup']), (-(1 if src in SPLIT2 else 0), Ld))
        soft_in = lambda site: 1 if site == dst else -1
        for site, up, dn in (('k', 'kup', 'kdn'), ('r', 'rup', 'rdn'), ('kb', 'kbup', 'kbdn'), ('rb', 'rbup', 'rbdn')):
            if site in ends:
                L[dn] = comb((1, L[up]), (soft_in(site), Ld))
        for tsite, tip, a, b in (('T1', 'tip1', 'k', 'r'), ('T2', 'tip2', 'kb', 'rb')):
            if tsite in ends:
                la = L.get(a + 'dn', L[a + 'up'])
                lb = L.get(b + 'dn', L[b + 'up'])
                L[tip] = comb((1, la), (1, lb))
                if ({'H1', 'T1'} <= ends) or ({'H2', 'T2'} <= ends):
                    # the soft gluon from the effective vertex to the QCD vertex C of the tip
                    L[tip] = comb((1, la), (1, lb), (soft_in('H' + tsite[1]), Ld))
        if src == 'leg1':
            L['leg1in'] = comb((1, {'p1': 1}), (-1, Ld))
        if src == 'leg2':
            L['leg2in'] = comb((1, {'p2': 1}), (-1, Ld))
        L['soft'] = dict(Ld)
        self.lines = L
        se = lambda site: ('soft', 'h' if site == dst else 't')
        V = []
        # splittings
        for leg, a, ext, up, upb, legin in (('leg1', 'a1', 'P1', 'kup', 'kbup', 'leg1in'), ('leg2', 'a2', 'P2', 'rup', 'rbup', 'leg2in')):
            if src == leg:
                V.append(('g3', [(ext, 'ext'), ('soft', 't'), (legin, 't')]))
                V.append(('g3', [(legin, 'h'), (up, 't'), (upb, 't')]))
            elif src == a:
                V.append(('g4', [(ext, 'ext'), ('soft', 't'), (up, 't'), (upb, 't')]))
            else:
                V.append(('g3', [(ext, 'ext'), (up, 't'), (upb, 't')]))
        # subsystems
        for sub, (sk, sr, sH, sT), (up1, up2, dn1, dn2, tip), eik in (
                (1, SUB1, ('kup', 'rup', 'kdn', 'rdn', 'tip1'), eik1), (2, SUB2, ('kbup', 'rbup', 'kbdn', 'rbdn', 'tip2'), eik2)):
            here = sorted(s_ for s_ in ends if sub_of(s_) == sub)
            if eik is not None or (rterm is not None and sub == sub_of(dst)):
                if len(here) != 1:
                    raise ValueError('eikonal/R replacement needs the soft gluon once on that subsystem')
                kind = 'EIK' if eik is not None else 'RT'
                V.append((kind, [(up1, 'h'), (up2, 'h'), se(here[0])], {'which': eik if eik is not None else rterm, 'sub': sub}))
                for lab in (dn1, dn2, tip):
                    self.lines.pop(lab, None)
                continue
            line1 = dn1 if sk in here else up1           # the lines that reach the hard vertex
            line2 = dn2 if sr in here else up2
            if sk in here:
                V.append(('g3', [(up1, 'h'), se(sk), (dn1, 't')]))
            if sr in here:
                V.append(('g3', [(up2, 'h'), se(sr), (dn2, 't')]))
            if sT in here and sH in here:                # soft gluon from the effective vertex to C
                V.append(('g4', [(line1, 'h'), (line2, 'h'), (tip, 't'), se(sH)]))
                V.append(('eff2', [(tip, 'h'), se(sT)]))
            elif sT in here:
                V.append(('g3', [(line1, 'h'), (line2, 'h'), (tip, 't')]))
                V.append(('eff2', [(tip, 'h'), se(sT)]))
            elif sH in here:
                V.append(('eff3', [(line1, 'h'), (line2, 'h'), se(sH)]))
            else:
                V.append(('eff2', [(line1, 'h'), (line2, 'h')]))
        self.vertices = [v if len(v) == 3 else (v[0], v[1], {}) for v in V]
        # bookkeeping of the dropped phases: (#g4, #eff2 - #propagators)
        n_g4 = sum(1 for v in self.vertices if v[0] == 'g4')
        n_eff2 = sum(1 for v in self.vertices if v[0] == 'eff2')
        n_prop = len(self.lines)
        self.phase_key = (n_g4, n_eff2 - n_prop)
        # consistency: momentum conservation at every vertex (symbolic)
        self._check_conservation()

    def _check_conservation(self):
        ext = {'P1': {'p1': 1}, 'P2': {'p2': 1}}
        for kind, slots, info in self.vertices:
            total = {}
            for lab, end in slots:
                d = ext[lab] if end == 'ext' else self.lines[lab]
                s = -1 if end == 't' else 1
                for k, v in d.items():
                    total[k] = total.get(k, 0) + s * v
            if kind == 'eff2' or kind == 'eff3' or kind in ('EIK', 'RT'):
                # H leaves with p3 (S1) or p4 = p1 + p2 - p3 (S2)
                labs = {lab for lab, _ in slots}
                if labs & {'kup', 'kdn', 'tip1', 'rup', 'rdn'}:
                    total['p3'] = total.get('p3', 0) - 1
                else:
                    for k, v in (('p1', -1), ('p2', -1), ('p3', 1)):
                        total[k] = total.get(k, 0) + v
            if any(total.values()):
                raise ArithmeticError(f'{self.name}: momentum not conserved at {kind} {slots}: {total}')


def region_vectors(diagram, scaling, co, cplus=None, cminus=0, x=P.X0, y=P.Y0):
    """Poly 4-vectors (Cartesian) of every line, in u = lambda"""
    (ep, em, et), _ = SCALINGS[scaling]
    if cplus is None:
        cplus = -diagram.sigma1
    Lp, Lm = U ** ep * co['la'], U ** em * co['lc']
    Lt = (U ** et * co['l1'], U ** et * co['l2'])
    Lv = RU.sud(Lp, Lm, *Lt)
    Kv = RU.sud(Poly.const(x) + cplus * Lp + U ** 2 * co['a'], U ** 2 * co['c'] + cminus * Lm,
                U * co['k1'], U * co['k2'])
    base = {'K': Kv, 'L': Lv, 'p1': tuple(Poly.const(c) for c in N1), 'p2': tuple(Poly.const(c) for c in N2),
            'p3': RU.sud(Poly.const(x), Poly.const(y), U * co['q1'], U * co['q2'])}
    out = {}
    for lab, d in diagram.lines.items():
        v = (Poly(), Poly(), Poly(), Poly())
        for sym, c in d.items():
            v = tuple(a + c * b for a, b in zip(v, base[sym]))
        out[lab] = v
    return out, base


def vdeg(v):
    return max([max((i for i, _ in c.c), default=0) for c in v])


# ---------------------------------------------------------------------------------------------
# the soft propagator: full, K, G (Grammer-Yennie at the jet end src)
# ---------------------------------------------------------------------------------------------
def jet_vector(diagram):
    """v = the light-cone vector opposite to the direction of the jet end src"""
    if diagram.src in ('kb', 'leg1', 'k'):
        return N2
    if diagram.src in ('rb', 'leg2', 'r'):
        return N1
    return None


def soft_numerator(gauge, variant, l, v):
    """(numerator tensor with axes (src index, dst index), extra scalar denominator, degree in l);
    full: the gauge propagator numerator; with g + Delta the gauge numerator (Delta = l_rho A_sigma
    + B_{sigma rho}, rho the far-end index):
      K = l_rho (v_sigma/(l.v) + A_sigma),   G = g - l_rho v_sigma/(l.v) + B_{sigma rho}"""
    T = np.zeros((4, 4), dtype=object)
    if variant == 'full':
        return gauge.numerator(l), gauge.extra(l), gauge.degree()
    lv = RU.dot(l, v)
    ll = RU.dot(l, l)
    if gauge.kind == 'feynman':
        if variant == 'K':
            for s in range(4):
                for r in range(4):
                    T[s][r] = v[s] * l[r]
            return T, lv, 1
        for s in range(4):
            T[s][s] += RU.ETA[s] * lv
            for r in range(4):
                T[s][r] -= v[s] * l[r]
        return T, lv, 1
    if gauge.kind == 'covariant':
        xi = gauge.param
        if variant == 'K':
            for s in range(4):
                for r in range(4):
                    T[s][r] = l[r] * (v[s] * ll - (1 - xi) * l[s] * lv)
            return T, lv * ll, 3
        for s in range(4):
            T[s][s] += RU.ETA[s] * lv
            for r in range(4):
                T[s][r] -= v[s] * l[r]
        return T, lv, 1
    n = gauge.param
    nl, nn = RU.dot(n, l), RU.dot(n, n)
    if variant == 'K':
        for s in range(4):
            for r in range(4):
                T[s][r] = l[r] * (v[s] * nl * nl - n[s] * nl * lv + nn * l[s] * lv)
        return T, lv * nl * nl, 3
    for s in range(4):
        T[s][s] += RU.ETA[s] * lv * nl
        for r in range(4):
            T[s][r] += -v[s] * l[r] * nl - l[s] * n[r] * lv
    return T, lv * nl, 2


# ---------------------------------------------------------------------------------------------
# polarisation sectors of an upstream collinear line (Feynman gauge)
# ---------------------------------------------------------------------------------------------
SECTORS = ('perp', 'S', 'Sbar', 'T')


def sector_numerator(name, p, nb):
    """(n.p)^2 times the piece 'name' of g in the exact decomposition, for a line p stored from
    tail (splitting) to head (far end), with nb the light-cone vector opposite to its direction:
      g = P_perp + S + Sbar + T,  S = p^h nb^t/(nb.p) (p at the far end), Sbar = nb^h p^t/(nb.p)
      (p at the splitting), T = -p^2 nb^h nb^t/(nb.p)^2,  P_perp the rest (orthogonal to p, nb).
    Axes (tail, head)."""
    T = np.zeros((4, 4), dtype=object)
    npd, pp = RU.dot(nb, p), RU.dot(p, p)
    for t in range(4):
        for h in range(4):
            s_ = npd * nb[t] * p[h]
            sb = npd * p[t] * nb[h]
            tt = -pp * nb[t] * nb[h]
            if name == 'S':
                T[t][h] = s_
            elif name == 'Sbar':
                T[t][h] = sb
            elif name == 'T':
                T[t][h] = tt
            else:
                T[t][h] = (npd * npd * RU.ETA[t] if t == h else 0) - s_ - sb - tt
    return T


SECTOR_NB = {'kup': N2, 'rup': N1, 'kbup': N2, 'rbup': N1}


# ---------------------------------------------------------------------------------------------
# colour
# ---------------------------------------------------------------------------------------------
def colour_tensors(diagram, f, choice):
    """[(array, labels)] for one assignment of the four-gluon colour structures (choice: dict vertex
    index -> 0, 1, 2); colour labels are the line labels (propagators carry delta)"""
    d = f.shape[0]
    delta = np.eye(d, dtype=object)
    out = []
    for i, (kind, slots, info) in enumerate(diagram.vertices):
        labs = [lab for lab, _ in slots]
        if kind in ('g3', 'eff3'):
            out.append((f, labs))
        elif kind == 'eff2':
            out.append((delta, labs))
        elif kind == 'g4':
            (a, b), (c, e) = RU.COLOUR4[choice[i]]
            out.append((f, [labs[a], labs[b], f'_e{i}']))
            out.append((f, [labs[c], labs[e], f'_e{i}']))
        elif kind == 'EIK':
            out.append((eikonal_colour(f, diagram, info), labs))
        elif kind == 'RT':
            out.append((f, labs))                        # R = f^{abc} [...] with (up1, up2, soft)
    return out


def eikonal_colour(f, diagram, info):
    """colour tensor (up1, up2, soft) of the full attachment that the eikonal vertex replaces:
    on the first upstream line: f^{(up1)(soft)(e)} delta^{e (up2)}; on the second:
    f^{(up2)(soft)(e)} delta^{(up1) e}"""
    if info['which'] == 'k':                              # first line (k or kb)
        return np.transpose(f, (0, 2, 1))                 # C[a][b][c] = f[a][c][b]
    return np.transpose(f, (2, 0, 1))                     # C[a][b][c] = f[b][c][a]


def colour_factors(diagram, f):
    g4 = [i for i, v in enumerate(diagram.vertices) if v[0] == 'g4']
    out = {}
    for ch in itertools.product(range(3), repeat=len(g4)):
        choice = dict(zip(g4, ch))
        T, labels = P.contract(colour_tensors(diagram, f, choice), lower=False)
        if sorted(labels) != ['P1', 'P2']:
            raise ArithmeticError(f'colour contraction left {labels}')
        if labels != ['P1', 'P2']:
            T = T.T
        out[ch] = sum(T[a][a] for a in range(f.shape[0]))           # colour-singlet projection
    return g4, out


# ---------------------------------------------------------------------------------------------
# Lorentz numerator at one point
# ---------------------------------------------------------------------------------------------
def custom_vertex(diagram, info, model, gauge, mom, m_soft, v):
    """tensor (up1, up2, soft) and its scalar denominator, for the eikonal vertex (EIK) or the
    remainder vertex (RT); mom: integer momenta of the lines; m_soft: soft momentum entering the
    subsystem; v: the jet vector (RT only)"""
    sub = info['sub']
    up1, up2 = ('kup', 'rup') if sub == 1 else ('kbup', 'rbup')
    a, b = mom[up1], mom[up2]
    if info['kind'] == 'EIK':
        Pv = a if info['which'] == 'k' else b
        V = RU.effective(model, a, b)
        T = np.zeros((4, 4, 4), dtype=object)
        for i, j, r in itertools.product(range(4), repeat=3):
            T[i][j][r] = -2 * Pv[r] * V[i][j]
        return T, 2 * RU.dot(Pv, m_soft)
    # RT: R_k = -Pi(K) D(K+m) V2(K+m, r) (alpha) or R_r = Pi(r) D(r+m) V2(K, r+m) (beta), times v^rho/(v.m)
    import ward as W
    if info['which'] == 'k':
        pm = RU.add(a, m_soft)
        X = W.mcontract(W.mcontract(W.Pi(a), 1, gauge.numerator(pm), 0), 1, RU.effective(model, pm, b), 0)
        X = -X
        den = RU.dot(pm, pm) * gauge.extra(pm)
    else:
        pm = RU.add(b, m_soft)
        X = W.mcontract(W.mcontract(W.Pi(b), 1, gauge.numerator(pm), 0), 1, RU.effective(model, a, pm), 1)
        X = np.transpose(X, (1, 0))
        den = RU.dot(pm, pm) * gauge.extra(pm)
    T = np.multiply.outer(X, np.array(v, dtype=object))
    return T, den * RU.dot(v, m_soft)


def diagram_kind(diagram, info):
    for kind, slots, inf in diagram.vertices:
        if inf is info:
            return kind
    raise KeyError


def lorentz_numerator(diagram, model, gauge, soft_variant, mom, choice, v, sectors=None):
    """N^{P1 P2} (upper) at integer momenta mom, for one assignment of the four-gluon structures"""
    tensors = []
    ext = {'P1': N1, 'P2': N2}
    for i, (kind, slots, info) in enumerate(diagram.vertices):
        labs, ps = [], []
        for lab, end in slots:
            if end == 'ext':
                labs.append(lab)
                ps.append(tuple(c * SCALE[0] for c in ext[lab]))
            else:
                labs.append(f'{lab}#{end}')
                p = mom[lab]
                ps.append(p if end == 'h' else RU.neg(p))
        if kind == 'g3':
            T = RU.V3(*ps)
        elif kind == 'g4':
            T = RU.V4(choice[i])
        elif kind == 'eff2':
            T = RU.effective(model, ps[0], ps[1])
        elif kind == 'eff3':
            T = RU.effective(model, ps[0], ps[1], ps[2])
        else:
            m_soft = ps[2]
            info = dict(info, kind=kind)
            T, _ = custom_vertex(diagram, info, model, gauge, mom, m_soft, v)
        tensors.append((T, labs))
    for lab in diagram.lines:
        p = mom[lab]
        if lab == 'soft':
            T, _, _ = soft_numerator(gauge, soft_variant, p, v)
        elif sectors and lab in sectors:
            T = sector_numerator(sectors[lab], p, SECTOR_NB[lab])
        else:
            T = gauge.numerator(p)
        tensors.append((T, [f'{lab}#t', f'{lab}#h']))
    T, labels = P.contract(tensors)
    if sorted(labels) != ['P1', 'P2']:
        raise ArithmeticError(f'Lorentz contraction left {labels}')
    return T if labels == ['P1', 'P2'] else T.T


SCALE = [1]


def soft_degree(gauge, variant):
    if variant == 'full':
        return gauge.degree()
    return {('feynman', 'K'): 1, ('feynman', 'G'): 1, ('covariant', 'K'): 3, ('covariant', 'G'): 1,
            ('axial', 'K'): 3, ('axial', 'G'): 2}[(gauge.kind, variant)]


def numerator_degree(diagram, model, gauge, soft_variant, vecs, sectors=None):
    """upper bound of the degree in u of the Lorentz numerator, and its homogeneity degree in the
    momenta (for the integer scaling)"""
    du, dm = 0, 0
    for kind, slots, info in diagram.vertices:
        degs = [0 if end == 'ext' else vdeg(vecs[lab]) for lab, end in slots]
        if kind == 'g3':
            du += max(degs)
            dm += 1
        elif kind == 'eff2':
            du += sum(degs)
            dm += 2
        elif kind == 'eff3':
            du += max(degs)
            dm += 1
        elif kind == 'EIK':
            du += degs[0] + degs[1] + max(degs[0], degs[1])
            dm += 3
        elif kind == 'RT':
            du += (4 + gauge.degree()) * max(degs)
            dm += 4 + gauge.degree()
    for lab in diagram.lines:
        if lab == 'soft':
            k = soft_degree(gauge, soft_variant)
        elif sectors and lab in sectors:
            k = 2
        else:
            k = gauge.degree()
        du += k * vdeg(vecs[lab])
        dm += k
    return du, dm


def scalar_denominator(diagram, model, gauge, soft_variant, vecs, v, sectors=None):
    """list of Poly factors of the scalar denominator"""
    fac = []
    for lab, p in vecs.items():
        fac.append(RU.dot(p, p))
        if lab == 'soft' and soft_variant != 'full':
            _, extra, _ = soft_numerator(gauge, soft_variant, p, v)
            fac.append(extra)
        elif sectors and lab in sectors:
            nbp = RU.dot(tuple(Poly.const(c) for c in SECTOR_NB[lab]), p)
            fac.append(nbp * nbp)
        else:
            e = gauge.extra(p)
            if not (isinstance(e, int) and e == 1):
                fac.append(e)
    for kind, slots, info in diagram.vertices:
        if kind in ('EIK', 'RT'):
            sub = info['sub']
            up1, up2 = ('kup', 'rup') if sub == 1 else ('kbup', 'rbup')
            a, b = vecs[up1], vecs[up2]
            lab, end = slots[2]
            m = vecs['soft'] if end == 'h' else RU.neg(vecs['soft'])
            if kind == 'EIK':
                Pv = a if info['which'] == 'k' else b
                fac.append(2 * RU.dot(Pv, m))
            else:
                pm = RU.add(a, m) if info['which'] == 'k' else RU.add(b, m)
                fac.append(RU.dot(pm, pm))
                e = gauge.extra(pm)
                if not (isinstance(e, int) and e == 1):
                    fac.append(e)
                fac.append(RU.dot(tuple(Poly.const(c) for c in v), m))
    return [Poly.lift(x) for x in fac]


def interpolate(xs, ys):
    """exact Newton interpolation; returns monomial coefficients"""
    n = len(xs)
    coef = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (xs[i] - xs[i - j])
    # convert Newton form to monomial
    poly = [F(0)] * n
    for i in range(n - 1, -1, -1):
        # poly = poly * (x - xs[i]) + coef[i]
        new = [F(0)] * n
        for k in range(n - 1):
            new[k + 1] += poly[k]
            new[k] -= xs[i] * poly[k]
        new[0] += coef[i]
        poly = new
    return poly


def evaluate(diagram, model, gauge, soft_variant, scaling, co, f, cplus=None, cminus=0, sectors=None):
    """exact numerator polynomials (helicity combinations) and denominator factors of a diagram"""
    vecs, base = region_vectors(diagram, scaling, co, cplus, cminus)
    v = jet_vector(diagram)
    if soft_variant != 'full' and v is None:
        raise ValueError('K/G split needs an eikonal jet end')
    vv = v
    g4, cols = colour_factors(diagram, f)
    if sectors and gauge.kind != 'feynman':
        raise ValueError('sectors are defined for Feynman gauge')
    du, dm = numerator_degree(diagram, model, gauge, soft_variant, vecs, sectors)
    M = du
    xs = list(range(1, M + 3))
    vals = {name: [] for name in ('11+22', '12-21', '11-22', '12+21')}
    for x in xs:
        mom_q = {lab: tuple(c.value(x, 0) for c in vec) for lab, vec in vecs.items()}
        D = 1
        for vec in mom_q.values():
            for c in vec:
                D = D * c.denominator // gcd(D, c.denominator)
        mom = {lab: tuple(int(c * D) for c in vec) for lab, vec in mom_q.items()}
        SCALE[0] = D
        N = np.zeros((4, 4), dtype=object)
        for ch, cval in cols.items():
            if cval == 0:
                continue
            choice = dict(zip(g4, ch))
            N = N + cval * lorentz_numerator(diagram, model, gauge, soft_variant, mom, choice, vv, sectors)
        norm = F(1, D ** dm)
        vals['11+22'].append((N[1][1] + N[2][2]) * norm)
        vals['12-21'].append((N[1][2] - N[2][1]) * norm)
        vals['11-22'].append((N[1][1] - N[2][2]) * norm)
        vals['12+21'].append((N[1][2] + N[2][1]) * norm)
    SCALE[0] = 1
    nums = {}
    for name, ys in vals.items():
        c = interpolate([F(x) for x in xs], ys)
        if c[-1] != 0:
            raise ArithmeticError(f'{diagram.name}: degree bound {M} too small')
        nums[name] = Poly({(i, 0): ci for i, ci in enumerate(c) if ci})
    dens = scalar_denominator(diagram, model, gauge, soft_variant, vecs, v, sectors)
    return {'num': nums, 'den': dens, 'phase': diagram.phase_key, 'colour': {str(k): v for k, v in cols.items()}}


# ---------------------------------------------------------------------------------------------
# powers of diagrams and sums
# ---------------------------------------------------------------------------------------------
def val(p):
    return p.t_valuation()


def combine(items):
    """items: [(sign, evaluated)] -> common denominator factors and numerator polynomials"""
    common = []
    for _, ev in items:
        need = list(common)
        for fac in ev['den']:
            if fac in need:
                need.remove(fac)
            else:
                common.append(fac)
    nums = {name: Poly() for name in items[0][1]['num']}
    for s, ev in items:
        rest = list(common)
        for fac in ev['den']:
            rest.remove(fac)
        mult = Poly.const(1)
        for fac in rest:
            mult = mult * fac
        for name in nums:
            nums[name] = nums[name] + s * ev['num'][name] * mult
    return nums, common


def power(items, scaling):
    """pointwise power P (lambda units) for nu = 0 and |nu| = 2; None if the combination vanishes"""
    if len({ev['phase'] for _, ev in items}) != 1:
        raise ArithmeticError('a sum of diagrams with different dropped phases')
    nums, dens = combine(items)
    vd = sum(val(f) for f in dens)
    measure = K_MEASURE + SCALINGS[scaling][1]
    out = {}
    for nu, names in ((0, ('11+22', '12-21')), (2, ('11-22', '12+21'))):
        vs = [val(nums[n]) for n in names if not nums[n].is_zero()]
        out[nu] = None if not vs else F(measure) - vd + min(vs)
    return out


def equal(items_a, items_b):
    """exact equality of two sums of diagrams (as rational functions of u)"""
    na, da = combine(items_a)
    nb, db = combine(items_b)
    A, B = Poly.const(1), Poly.const(1)
    for f in db:
        A = A * f
    for f in da:
        B = B * f
    return all((na[n] * A - nb[n] * B).is_zero() for n in na)
