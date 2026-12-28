"""Exact polynomial checks for Appendix B of sparsity.tex. Python 3.10+."""

from fractions import Fraction as Q
from functools import cache
from math import comb, factorial
from pathlib import Path

if not __debug__:
    raise SystemExit("Run this script without -O so all arithmetic checks are enabled.")


class Poly(tuple):
    """Polynomial over Q with coefficients in ascending order."""

    def __new__(cls, coeffs):
        a = list(map(Q, coeffs)) or [Q(0)]
        while len(a) > 1 and not a[-1]:
            a.pop()
        return tuple.__new__(cls, a)

    def __add__(self, other):
        a = list(self)
        for i, c in enumerate(other):
            if i == len(a):
                a.append(c)
            else:
                a[i] += c
        return Poly(a)

    def __sub__(self, other):
        return self + other * (-1)

    def __mul__(self, other):
        if isinstance(other, (int, Q)):
            return Poly(c * other for c in self)
        a = [Q(0)] * (len(self) + len(other) - 1)
        for i, c in enumerate(self):
            for j, d in enumerate(other):
                a[i + j] += c * d
        return Poly(a)

    def __pow__(self, n):
        assert n >= 0
        p = Poly([1])
        for _ in range(n):
            p = p * self
        return p

    def derivative(self):
        return Poly(i * c for i, c in enumerate(self) if i)

    def divide_by_L(self):
        q = [self[-1]]
        for c in self[-2:0:-1]:
            q.append(c - q[-1])
        assert len(self) >= 2 and q[-1] == self[0]
        return Poly(reversed(q))

    def value(self, x):
        return sum(c * x**i for i, c in enumerate(self))


ZERO, ONE, X = Poly([0]), Poly([1]), Poly([0, 1])
L, C = ONE + X, Poly([2, -3, 2])
F = L * C
D = (3, 15, 105, 2625, 144375)
N = 4


def power_sum(d):
    """Solve P(n) - P(n-1) = n**d, P(0) = 0, by descending degree."""
    p = [Q(0)] * (d + 2)
    for k in range(d, -1, -1):
        rest = sum((-1)**(j-k) * comb(j, k) * p[j] for j in range(k + 2, d + 2))
        p[k + 1] = (Q(int(k == d)) + rest) / (k + 1)
    return p


def sinc(i):
    return Q((-3)**i, factorial(2*i + 1))


@cache
def lam(a):
    """Coefficients of -log(sinc(sqrt(3v))) from its derivative."""
    return -sinc(a) - sum(Q(i, a) * lam(i) * sinc(a - i) for i in range(1, a))


# Truncated series are dictionaries (tau degree, S degree) -> Poly.
UNIT = {(0, 0): ONE}


def add(*series):
    out = {}
    for a in series:
        for k, f in a.items():
            out[k] = out.get(k, ZERO) + f
    return {k: f for k, f in out.items() if f != ZERO}


def mul(a, b):
    out = {}
    for (i, j), f in a.items():
        for (k, l), g in b.items():
            if i + k <= N:
                key = i + k, j + l
                out[key] = out.get(key, ZERO) + f * g
    return add(out)


def solve(b):
    """Compute the coefficients of W*U/3 at t=tau*F**2."""
    tail = {(1, 0): F * Poly([1, -1, 1]), (3, 0): F**5 * (1 + b*b)}
    W = add(UNIT, tail)
    inv = UNIT
    for _ in range(N):
        inv = add(UNIT, mul({k: f * (-1) for k, f in tail.items()}, inv))
    assert mul(W, inv) == UNIT

    log_E = {}
    inv_a = inv
    for a in range(2, N + 2):
        inv_a = mul(inv_a, inv)
        p = power_sum(2*a)
        # The direct parity term of A_a starts at degree 3*a >= 6 here.
        for ell in range(N + 2 - a):
            k = 2*a + 1 - ell
            bracket = (ONE + X**k) * (2**k - 1) - L**k
            part = bracket * p[k] * F**(a - 2 + 2*ell) * (-lam(a))
            log_E = add(log_E, mul({(a - 1 + ell, a): part}, inv_a))

    # n*E_n = [tau**n] tau*(log E)'*E.
    E = UNIT
    for n in range(1, N + 1):
        row = {}
        for (i, k), f in log_E.items():
            for (j, l), g in E.items():
                if i + j == n:
                    key = n, k + l
                    row[key] = row.get(key, ZERO) + f * g * Q(i, n)
        E = add(E, row)

    def update(U):
        powers = [UNIT]
        for _ in range(2*N + 1):
            powers.append(mul(powers[-1], U))
        result = UNIT
        for (j, k), f in E.items():
            if not j:
                continue
            assert k <= 2*j
            # Explicit coefficients of He_(2k+2)(sqrt(U)).
            n = 2*k + 2
            for i in range(k + 2):
                c = factorial(n) // (factorial(n - 2*i) * 2**i * factorial(i))
                term = {(j, 0): f * ((-1)**(k + i + 1) * c)}
                result = add(result, mul(term, powers[k + 1 - i]))
        return result

    U = UNIT
    for _ in range(N):
        U = update(U)
    assert U == update(U)
    WU = mul(W, U)
    return [WU[j, 0] * Q(1, 3) for j in range(N + 1)]


def check_nonnegative(f, parts):
    """Test every coefficient after the interval substitution in Appendix B."""
    d = len(f) - 1
    for i in range(parts):
        u = Poly([i, i + 1])
        q = ZERO
        for j, c in enumerate(f):
            q = q + u**j * (L * parts)**(d - j) * c
        assert min(q) >= 0


def check_bound(p, j, order, bound, parts):
    a, c = j - 1, 2*j - 1
    for _ in range(order):
        p = p.derivative() * F - p * (C * a + C.derivative() * L * c)
        a, c = a + 1, c + 1
    if (j, order) == (1, 3):
        assert p.value(1) == 0
    scaled = L**a * C**c * (D[j] * bound)
    for sign in (-1, 1):
        check_nonnegative(scaled + p * sign, parts)


def main():
    output = []
    bounds = {1: [(3, 28, 4), (4, 178, 2)], 2: [(2, 23, 1)],
              3: [(1, 7, 2)], 4: [(0, 9, 1)]}
    assert (lam(1), lam(2)) == (Q(1, 2), Q(1, 20))
    for b in (1, 2):
        values = solve(b)
        assert values[0] == (Q(1, 3),)
        for j in range(1, N + 1):
            p = values[j] * D[j]
            for _ in range(j):
                p = p.divide_by_L()
            assert len(p) == 4*j + 1 and p == p[::-1]
            assert all(c.denominator == 1 for c in p)
            output.append(f"b={b} j={j} D={D[j]} P={list(map(int, p))}")
            if j == 3:
                table = [int(p.value(i)) % 5 for i in range(5)] + [int(p[-1]) % 5]
                assert table == [3, 1, 4, 4, 3, 3]
                output.append(f"Projective values mod 5: {table}")
            for order, bound, parts in bounds[j]:
                check_bound(p, j, order, bound, parts)
                output.append(f"order={order} bound={bound} parts={parts}")
        output.append("Third derivative of y1 at 1 equals zero.")
    actual = "\n".join(output) + "\n"
    print(actual, end="")
    expected = Path(__file__).with_name("expected.txt").read_text(encoding="ascii")
    if actual != expected:
        raise SystemExit("Output differs from expected.txt")


if __name__ == "__main__":
    main()
