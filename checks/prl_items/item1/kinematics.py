#!/usr/bin/env python3
"""The longitudinal fractions of p3 are analytic in q^2 at q = 0 away from threshold.

With p3 = x p1 + y p2 + q_perp, p4 = p1 + p2 - p3, q_perp^2 = -|q|^2 and s = 2 p1.p2, the mass
shells p3^2 = m1^2, p4^2 = m2^2 give

    x + y = sigma = 1 - (m2^2 - m1^2)/s,        x y = pi(Q) = (m1^2 + Q)/s,     Q = |q|^2.

x(Q) is the root of z^2 - sigma z + pi(Q) = 0 with x(0) = x0; its derivative is
dx/dQ = -(1/s)/(2x - sigma) = (1/s)/(y - x), finite iff x0 != y0, i.e. strictly above threshold
(for m1 = m2: s > 4 m^2). The Taylor coefficients of x(Q) and y(Q) = sigma - x(Q) follow from the
recursion below; the check verifies, in exact arithmetic, that the truncated series satisfy both
mass-shell conditions through the order computed, at three kinematic points (the first two are the
scan points x0, y0 = 3/7, 2/5 and 1/3, 5/8), and that the recursion is impossible (division by
zero) at threshold x0 = y0 (negative control).

    python3 kinematics.py
"""
from fractions import Fraction as F


def series(s, x0, y0, order):
    """Taylor coefficients x_0..x_order of x(Q) at the point with fractions x0, y0 at q = 0
    (m1^2 = x0 y0 s, m2^2 = (1 - x0)(1 - y0) s)"""
    x0, y0 = F(x0), F(y0)
    sigma = x0 + y0
    lead = 2 * x0 - sigma                                 # = x0 - y0
    if lead == 0:
        raise ZeroDivisionError('x0 = y0: threshold, x(Q) is not analytic in Q')
    # x(Q)^2 - sigma x(Q) + x0 y0 + Q/s = 0, order n >= 1:
    # (2 x0 - sigma) x_n + sum_{k=1}^{n-1} x_k x_{n-k} + [n == 1]/s = 0
    x = [x0]
    for n in range(1, order + 1):
        conv = sum((x[k] * x[n - k] for k in range(1, n)), F(0))
        x.append(-(conv + (F(1, s) if n == 1 else 0)) / lead)
    return x, sigma


def check(s, x0, y0, order=6):
    x, sigma = series(s, x0, y0, order)
    m1sq, m2sq = F(x0) * F(y0) * s, (1 - F(x0)) * (1 - F(y0)) * s
    y = [sigma - x[0]] + [-c for c in x[1:]]
    # p3^2 = x y s - Q = m1^2
    prod = [s * sum(x[k] * y[n - k] for k in range(n + 1)) for n in range(order + 1)]
    prod[1] -= 1
    if prod != [m1sq] + [F(0)] * order:
        raise ArithmeticError('p3^2 != m1^2')
    # p4^2 = (1 - x)(1 - y) s - Q = m2^2
    one_minus = [[1 - c[0]] + [-v for v in c[1:]] for c in (x, y)]
    p4 = [s * sum(one_minus[0][k] * one_minus[1][n - k] for k in range(n + 1)) for n in range(order + 1)]
    p4[1] -= 1
    if p4 != [m2sq] + [F(0)] * order:
        raise ArithmeticError('p4^2 != m2^2')
    return {'s': s, 'x0': str(x0), 'y0': str(y0), 'm1^2': str(m1sq), 'm2^2': str(m2sq),
            'x_n': [str(c) for c in x], 'order': order}


POINTS = [(4, F(3, 7), F(2, 5)), (4, F(1, 3), F(5, 8)), (1, F(4, 5), F(1, 10))]   # the first two: the scan points


def main():
    out = []
    for s, a, b in POINTS:
        out.append(check(s, a, b))
    try:
        series(4, F(1, 2), F(1, 2), 3)                   # x0 = y0: m1 = m2, s = 4 m^2, threshold
        raise AssertionError('threshold not detected')
    except ZeroDivisionError:
        pass
    return out


if __name__ == '__main__':
    for r in main():
        print('s', r['s'], 'x0', r['x0'], 'y0', r['y0'], 'm1^2', r['m1^2'], 'm2^2', r['m2^2'], 'x_1', r['x_n'][1], 'x_2', r['x_n'][2])
    print('threshold: recursion impossible, as required')
