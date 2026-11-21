#!/usr/bin/env python3
"""Exact rational linear programming with independently verifiable certificates.

Problem form (all data rational, all variables free):

    maximise  c.u   subject to   A_eq u = b_eq,   A_ub u <= b_ub.

solve() runs a two-phase tableau simplex with Bland's rule in Fraction arithmetic and returns
either an optimal point with a dual solution, or a Farkas vector proving infeasibility.
verify_optimal() and verify_farkas() check a claimed certificate from the problem data alone;
they do not use the solver, so a certificate found by any other route is checked the same way.

    optimal:     u feasible;  nu >= 0;  A_eq^T mu + A_ub^T nu = c;  c.u = mu.b_eq + nu.b_ub
    infeasible:  nu >= 0;  A_eq^T mu + A_ub^T nu = 0;  mu.b_eq + nu.b_ub < 0
"""
from fractions import Fraction as F


class LPError(ArithmeticError):
    pass


def _dot(a, b):
    return sum((x * y for x, y in zip(a, b)), F(0))


def verify_optimal(c, A_eq, b_eq, A_ub, b_ub, u, mu, nu):
    n = len(c)
    for row, rhs in zip(A_eq, b_eq):
        if _dot(row, u) != rhs:
            raise LPError('primal equality violated')
    for row, rhs in zip(A_ub, b_ub):
        if _dot(row, u) > rhs:
            raise LPError('primal inequality violated')
    if any(v < 0 for v in nu):
        raise LPError('negative multiplier of an inequality')
    for j in range(n):
        s = sum((mu[i] * A_eq[i][j] for i in range(len(A_eq))), F(0))
        s += sum((nu[i] * A_ub[i][j] for i in range(len(A_ub))), F(0))
        if s != c[j]:
            raise LPError('dual equality violated')
    value = _dot(c, u)
    if value != _dot(mu, b_eq) + _dot(nu, b_ub):
        raise LPError('duality gap')
    return value


def verify_bound(c, A_eq, b_eq, A_ub, b_ub, mu, nu):
    """A dual feasible point alone: proves c.u <= returned value for every feasible u."""
    n = len(c)
    if any(v < 0 for v in nu):
        raise LPError('negative multiplier of an inequality')
    for j in range(n):
        s = sum((mu[i] * A_eq[i][j] for i in range(len(A_eq))), F(0))
        s += sum((nu[i] * A_ub[i][j] for i in range(len(A_ub))), F(0))
        if s != c[j]:
            raise LPError('dual equality violated')
    return _dot(mu, b_eq) + _dot(nu, b_ub)


def verify_farkas(A_eq, b_eq, A_ub, b_ub, mu, nu, n):
    if any(v < 0 for v in nu):
        raise LPError('negative multiplier of an inequality')
    for j in range(n):
        s = sum((mu[i] * A_eq[i][j] for i in range(len(A_eq))), F(0))
        s += sum((nu[i] * A_ub[i][j] for i in range(len(A_ub))), F(0))
        if s != 0:
            raise LPError('Farkas combination does not vanish')
    if not _dot(mu, b_eq) + _dot(nu, b_ub) < 0:
        raise LPError('Farkas combination is not negative')
    return True


def _pivot(T, basis, r, j):
    piv = T[r][j]
    T[r] = [v / piv for v in T[r]]
    row = T[r]
    for i in range(len(T)):
        if i != r:
            f = T[i][j]
            if f != 0:
                T[i] = [a - f * b for a, b in zip(T[i], row)]
    basis[r] = j


def _simplex(T, basis, cost, allowed):
    """minimise cost.x on the canonical tableau T = [B^-1 A | B^-1 b]; Bland's rule."""
    m = len(T)
    N = len(T[0]) - 1
    while True:
        enter = None
        for j in allowed:
            if j in basis:
                continue
            red = cost[j] - sum((cost[basis[i]] * T[i][j] for i in range(m)), F(0))
            if red < 0:
                enter = j
                break
        if enter is None:
            return 'optimal'
        best = None
        for i in range(m):
            if T[i][enter] > 0:
                ratio = T[i][N] / T[i][enter]
                if best is None or ratio < best[0] or (ratio == best[0] and basis[i] < basis[best[1]]):
                    best = (ratio, i)
        if best is None:
            return 'unbounded'
        _pivot(T, basis, best[1], enter)


def solve(c, A_eq, b_eq, A_ub, b_ub):
    c = [F(v) for v in c]
    A_eq = [[F(v) for v in row] for row in A_eq]
    A_ub = [[F(v) for v in row] for row in A_ub]
    b_eq = [F(v) for v in b_eq]
    b_ub = [F(v) for v in b_ub]
    n, me, mu_ = len(c), len(A_eq), len(A_ub)
    m = me + mu_
    if m == 0:
        if any(v != 0 for v in c):
            return {'status': 'unbounded'}
        return {'status': 'optimal', 'u': [F(0)] * n, 'value': F(0), 'mu': [], 'nu': []}
    # columns: u+ (n), u- (n), slacks (mu_), artificials (m)
    ncol = 2 * n + mu_ + m
    T, sign = [], []
    for i in range(m):
        row = A_eq[i] if i < me else A_ub[i - me]
        rhs = b_eq[i] if i < me else b_ub[i - me]
        full = list(row) + [-v for v in row] + [F(0)] * mu_ + [F(0)] * m + [rhs]
        if i >= me:
            full[2 * n + (i - me)] = F(1)
        s = F(-1) if rhs < 0 else F(1)
        full = [s * v for v in full]
        full[2 * n + mu_ + i] = F(1)
        T.append(full)
        sign.append(s)
    basis = [2 * n + mu_ + i for i in range(m)]
    art = set(basis)
    structural = list(range(2 * n + mu_))
    cost1 = [F(0)] * (2 * n + mu_) + [F(1)] * m
    _simplex(T, basis, cost1, structural)
    phase1 = sum((T[i][ncol] for i in range(m) if basis[i] in art), F(0))

    def duals(cost):
        # y = c_B B^-1; the artificial column of row i holds B^-1 e_i
        y = [sum((cost[basis[k]] * T[k][2 * n + mu_ + i] for k in range(m)), F(0)) for i in range(m)]
        y = [sign[i] * y[i] for i in range(m)]
        return [-v for v in y[:me]], [-v for v in y[me:]]

    if phase1 > 0:
        mu, nu = duals(cost1)
        return {'status': 'infeasible', 'mu': mu, 'nu': nu}
    for i in range(m):                      # drive remaining artificials out of the basis
        if basis[i] in art:
            for j in structural:
                if T[i][j] != 0 and j not in basis:
                    _pivot(T, basis, i, j)
                    break
    cost2 = [-v for v in c] + list(c) + [F(0)] * mu_ + [F(0)] * m
    status = _simplex(T, basis, cost2, structural)
    if status == 'unbounded':
        return {'status': 'unbounded'}
    x = [F(0)] * ncol
    for i in range(m):
        x[basis[i]] = T[i][ncol]
    u = [x[j] - x[n + j] for j in range(n)]
    mu, nu = duals(cost2)
    return {'status': 'optimal', 'u': u, 'value': _dot(c, u), 'mu': mu, 'nu': nu}


def solve_checked(c, A_eq, b_eq, A_ub, b_ub):
    """solve() followed by the independent verification of its certificate."""
    out = solve(c, A_eq, b_eq, A_ub, b_ub)
    c = [F(v) for v in c]
    A_eq = [[F(v) for v in row] for row in A_eq]
    A_ub = [[F(v) for v in row] for row in A_ub]
    b_eq = [F(v) for v in b_eq]
    b_ub = [F(v) for v in b_ub]
    if out['status'] == 'optimal':
        verify_optimal(c, A_eq, b_eq, A_ub, b_ub, out['u'], out['mu'], out['nu'])
    elif out['status'] == 'infeasible':
        verify_farkas(A_eq, b_eq, A_ub, b_ub, out['mu'], out['nu'], len(c))
    else:
        raise LPError('unbounded programme')
    return out


def _selftest():
    import random
    from scipy.optimize import linprog
    rng = random.Random(7)
    counts = {'optimal': 0, 'infeasible': 0, 'unbounded': 0}
    for trial in range(400):
        n = rng.randint(1, 5)
        me, mu_ = rng.randint(0, 3), rng.randint(1, 6)
        A_eq = [[rng.randint(-3, 3) for _ in range(n)] for _ in range(me)]
        A_ub = [[rng.randint(-3, 3) for _ in range(n)] for _ in range(mu_)]
        b_eq = [rng.randint(-4, 4) for _ in range(me)]
        b_ub = [rng.randint(-4, 6) for _ in range(mu_)]
        c = [rng.randint(-3, 3) for _ in range(n)]
        # bounded box so that 'unbounded' is rare but possible to compare
        for j in range(n):
            e = [0] * n
            e[j] = 1
            A_ub.append(e)
            b_ub.append(10)
            A_ub.append([-v for v in e])
            b_ub.append(10)
        try:
            out = solve_checked(c, A_eq, b_eq, A_ub, b_ub)
        except LPError as err:
            raise LPError(f'trial {trial}: {err}')
        ref = linprog([-v for v in c], A_ub=A_ub, b_ub=b_ub, A_eq=A_eq or None, b_eq=b_eq or None,
                      bounds=[(None, None)] * n, method='highs')
        counts[out['status']] += 1
        if out['status'] == 'optimal':
            assert ref.status == 0 and abs(-ref.fun - float(out['value'])) < 1e-7, (trial, ref.status)
        else:
            assert ref.status == 2, (trial, ref.status)
    return counts


if __name__ == '__main__':
    print('exact simplex against HiGHS on random programmes:', _selftest())
