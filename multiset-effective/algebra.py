"""Formal Hermite transform and exact substitution at the four test points.

A monomial is a sorted tuple of indices. Index 1 represents r, and j >= 2
represents R_j. The empty tuple is the constant monomial.
"""

from functools import cache
from math import comb

from arithmetic import F, L, WINDOWS
from central import collect, log_coefficient


def add(*polys):
    return collect((k, c) for p in polys for k, c in p.items())


def multiply(p, q):
    return collect((tuple(sorted(k+h)), a*b) for k, a in p.items() for h, b in q.items())


def continuous(p):
    return sum(c for k, c in p.items() if 1 not in k)


@cache
def hermite_at_one(n):
    if n < 2:
        return 1
    return hermite_at_one(n-1) - (n-1)*hermite_at_one(n-2)


@cache
def transform(b):
    """H_b(1+x), indexed first by tau degree, then by x degree."""
    # Log terms (degree in tau, degree in y^2, monomial, coefficient).
    terms = [(j-1, j, (j,), -log_coefficient(j)) for j in range(2, L+2)]
    terms += [(3*j, j, (1,)*j, -log_coefficient(j)*(1+b**(2*j)))
              for j in range(1, L//3+1)]
    exp_series = [{((), 0): F(1)}]
    for m in range(1, L+1):
        exp_series.append(collect(
            ((tuple(sorted(key+factor)), j+h), c*a*F(i, m))
            for i, j, factor, c in terms if i <= m
            for (key, h), a in exp_series[m-i].items()))
    return [[collect((key, c*(-1)**(j+1)*comb(2*j+2, h)*hermite_at_one(2*j+2-h))
                     for (key, j), c in p.items() if h <= 2*j+2)
             for h in range(4*m+3)] for m, p in enumerate(exp_series)]


def base():
    """Z - 1."""
    return [{}, {(): F(2, 5)}, {(): F(26, 175)}, {(): F(-4, 125)},
            {(): F(-10286, 67375)}]


def shifted(b, sign):
    """Z_b - 1, with sign +1 at the lower endpoint and -1 at the upper."""
    assert sign in (1, -1)
    alpha = WINDOWS[b][0 if sign == 1 else 1]
    z = base()
    z[1] = {(2,): F(2, 5)}
    z[2] = {(2, 2): F(-12, 25), (3,): F(22, 35)}
    z[3][(1,)] = 6*alpha
    assert [continuous(p) for p in z] == [continuous(p) for p in base()]
    return z


def compose(q, z):
    """Substitute x=z(tau), of zero constant term, up to degree L in tau."""
    power = [{(): F(1)}] + [{} for _ in range(L)]
    result = [{} for _ in range(L+1)]
    for h in range(L+1):
        for i, row in enumerate(q):
            if h < len(row):
                for j in range(h, L+1-i):
                    result[i+j] = add(result[i+j], multiply(power[j], row[h]))
        power = [add(*(multiply(power[i-j], z[j])
                       for j in range(1, min(i+1, len(z))))) for i in range(L+1)]
    return result


@cache
def spline_series():
    rows = [[{(): continuous(p)} for p in row] for row in transform(1)]
    series = [continuous(p) for p in compose(rows, base())]
    assert not any(series[:5])
    return series


@cache
def gap(b, sign):
    """Coefficients g_0,...,g_L, with H^circ(Z) subtracted."""
    g = compose(transform(b), shifted(b, sign))
    for p, c in zip(g, spline_series()):
        assert continuous(p) == c
        if c:
            p[()] = p.get((), 0) - c
            if p[()] == 0:
                del p[()]
        assert continuous(p) == 0
    assert all(not p for p in g[:3])
    alpha = WINDOWS[b][0 if sign == 1 else 1]
    assert g[3] == {(): F(8, 125), (2, 2, 2): F(252, 125), (2, 3): F(-164, 35),
                    (4,): F(456, 175), (1,): 1+b*b-12*alpha}
    return g
