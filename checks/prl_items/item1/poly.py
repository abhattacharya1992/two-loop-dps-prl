#!/usr/bin/env python3
"""Exact polynomials in two variables t and s with Fraction coefficients.

t = lambda^(1/2) is the expansion parameter of a region; s multiplies the transverse momentum q of
p3 (q -> s q), so that the dependence of a quantity on q is its dependence on s. A polynomial is a
dictionary {(i, j): c} for the monomial c t^i s^j; zero coefficients are never stored.
"""
from fractions import Fraction as F


class Poly:
    __slots__ = ('c',)

    def __init__(self, coeffs=None):
        self.c = {}
        if coeffs:
            for k, v in coeffs.items():
                v = F(v)
                if v:
                    self.c[k] = v

    @staticmethod
    def const(v):
        return Poly({(0, 0): v})

    @staticmethod
    def lift(v):
        return v if isinstance(v, Poly) else Poly.const(v)

    def __add__(self, other):
        other = Poly.lift(other)
        out = dict(self.c)
        for k, v in other.c.items():
            w = out.get(k, 0) + v
            if w:
                out[k] = w
            else:
                out.pop(k, None)
        p = Poly()
        p.c = out
        return p

    __radd__ = __add__

    def __neg__(self):
        p = Poly()
        p.c = {k: -v for k, v in self.c.items()}
        return p

    def __sub__(self, other):
        return self + (-Poly.lift(other))

    def __rsub__(self, other):
        return Poly.lift(other) - self

    def __mul__(self, other):
        if not isinstance(other, Poly):
            other = F(other)
            p = Poly()
            p.c = {k: v * other for k, v in self.c.items()} if other else {}
            return p
        out = {}
        for (i1, j1), a in self.c.items():
            for (i2, j2), b in other.c.items():
                k = (i1 + i2, j1 + j2)
                out[k] = out.get(k, 0) + a * b
        p = Poly()
        p.c = {k: v for k, v in out.items() if v}
        return p

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = F(other)                                 # division by a number only
        return self * (1 / other)

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError('non-negative integer powers only')
        out = Poly.const(1)
        for _ in range(n):
            out = out * self
        return out

    def __eq__(self, other):
        return isinstance(other, (Poly, int, F)) and (self - Poly.lift(other)).c == {}

    def __hash__(self):
        return hash(tuple(sorted(self.c.items())))

    def is_zero(self):
        return not self.c

    def t_valuation(self):
        """lowest power of t with a nonzero coefficient (None for the zero polynomial)"""
        return min(i for i, _ in self.c) if self.c else None

    def s_degree(self):
        return max((j for _, j in self.c), default=0)

    def depends_on_s(self):
        return any(j > 0 for _, j in self.c)

    def t_coefficient(self, i):
        """the coefficient of t^i, a polynomial in s (as a Poly in s only)"""
        return Poly({(0, j): v for (k, j), v in self.c.items() if k == i})

    def leading_in_t(self):
        v = self.t_valuation()
        return None if v is None else self.t_coefficient(v)

    def at(self, t=None, s=None):
        """substitute t and/or s by numbers; returns a Poly"""
        out = {}
        for (i, j), v in self.c.items():
            fac = v
            ii, jj = i, j
            if t is not None:
                fac *= F(t) ** i
                ii = 0
            if s is not None:
                fac *= F(s) ** j
                jj = 0
            out[(ii, jj)] = out.get((ii, jj), 0) + fac
        return Poly(out)

    def value(self, t, s):
        return sum((v * F(t) ** i * F(s) ** j for (i, j), v in self.c.items()), F(0))

    def __repr__(self):
        if not self.c:
            return '0'
        return ' + '.join(f'({v})t^{i}s^{j}' for (i, j), v in sorted(self.c.items()))


T = Poly({(1, 0): 1})
S = Poly({(0, 1): 1})


def selftest():
    a = T * 3 + S * F(1, 2) + 1
    b = a * a - (T * T * 9 + S * S * F(1, 4) + 1 + T * S * 3 + T * 6 + S)
    assert b.is_zero(), b
    assert (T ** 3 * S).t_valuation() == 3 and (T ** 3 * S).depends_on_s()
    assert (a.leading_in_t() == Poly.const(1) + S * F(1, 2))
    assert a.value(2, 4) == 9
    return True


if __name__ == '__main__':
    print('poly selftest', selftest())
