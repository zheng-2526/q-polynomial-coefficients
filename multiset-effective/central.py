"""Polynomial majorants, integrated remainders and Bernstein bounds."""

from functools import cache
from math import comb, factorial, prod

from arithmetic import F, L, T
from tails import gaussian_tail


def collect(terms):
    """Combine equal monomials. A scalar coefficient is an integer or Fraction."""
    p = {}
    for key, c in terms:
        p[key] = p.get(key, 0) + c
    return {key: c for key, c in p.items() if c}


@cache
def log_coefficient(j):
    """Coefficient of u^(2j) in -log sinc(sqrt(3) u), by differentiation."""
    def sinc(i):
        return F((-3)**i, factorial(2*i+1))
    return -sinc(j) - sum(F(i, j)*log_coefficient(i)*sinc(j-i) for i in range(1, j))


def add(*polys):
    return collect((j, c) for poly in polys for j, c in poly.items())


def multiply(p, q, scale=1):
    return collect((i+j, a*b*scale) for i, a in p.items() for j, b in q.items())


@cache
def moment(j):
    """Half-Gaussian moments with the factor sqrt(2/pi), rounded up for odd j."""
    if j % 2 == 0:
        return F(prod(range(1, j, 2)))
    return F(4, 5) * prod(range(2, j, 2))


def integrate(poly, order, tail=False):
    mass = gaussian_tail if tail else moment
    return sum(c * mass(j+order) for j, c in poly.items())


class Majorants:
    """Global, continuous, or restricted to a >= cutoff >= 1/2.

    An index of 1 denotes r. Indices j >= 2 denote R_j.
    Derivative bounds are divided by r throughout.
    """

    def __init__(self, cutoff=None, continuous=False):
        self.continuous = continuous
        if continuous:
            self.r, self.B = F(0), F(1)
        elif cutoff is None:
            self.r, self.B = F(3), F(3)
        else:
            assert isinstance(cutoff, F) and F(1, 2) <= cutoff < 1
            self.r, self.B = (1-cutoff)**2/cutoff, 1/cutoff

    @cache
    def change(self, j):
        if self.continuous:
            return F(0)
        if j == 1:
            return F(1)
        d = F(17, 50)
        factor = sum((j-1-i)*self.B**i for i in range(j-1))
        return (self.B/3 + self.r*d*d)*factor + d*j

    @cache
    def upper(self, j):
        if j == 1:
            return self.r
        if self.continuous:
            return F(1)
        return min(3**j*(F(1, 2*j+1)+T), 1+self.r*self.change(j),
                   (1+F(17, 50)*self.r)*self.B**(j-1))

    @cache
    def log_term(self, i, diff=False):
        """The polynomials U_i and V_i in the paper."""
        value = self.change if diff else self.upper
        p = {2*i+2: log_coefficient(i+1)*value(i+1)}
        if i % 3 == 0 and not self.continuous:
            h = i//3
            p[2*h] = log_coefficient(h)*(1+4**h)*self.r**(h-int(diff))
        return p

    @cache
    def coefficient(self, i, diff=False):
        """B_i or the bound on the derivative of P_i divided by r."""
        if i == 0:
            return {} if diff else {0: F(1)}
        return add(*(multiply(self.log_term(h, diff), self.coefficient(i-h),
                              1 if diff else F(h, i)) for h in range(1, i+1)))

    @cache
    def log_tail(self, i, diff=False):
        """Logarithmic tail, with T^i removed."""
        p = {2*i+2: self.log_term(i, diff)[2*i+2]}
        j = i+2
        if diff:
            assert not self.continuous
            rj = F(3**j, 2)
        elif self.continuous:
            rj = 1
        else:
            rj = 3**j * (F(1, 2*j+1) + T)
        p[2*j] = log_coefficient(j)*rj*5*T
        if not self.continuous:
            h = (i+2)//3
            assert 2*h < 2*i+2
            p[2*h] = 2*self.log_term(3*h, diff)[2*h]*T**(3*h-i)
        return p

    @cache
    def remainder(self, h, diff=False):
        """ODE bounds with T^(h+1) removed."""
        if diff:
            return add(self.log_tail(h+1, True),
                       *(multiply(self.log_term(i, True), self.remainder(h-i))
                         for i in range(1, h+1)))
        return add(*(multiply(self.coefficient(m), self.log_tail(h+1-m))
                     for m in range(h+1)))

    def total(self, order, diff=False):
        """Central contribution plus the tail of the polynomial, before true tails."""
        central = integrate(self.remainder(L, diff), order)*T**(L+1)
        tail = sum(integrate(self.coefficient(m, diff), order, tail=True) * T**m
                   for m in range(L+1))
        return central + tail

    def correction(self, order):
        return sum(integrate(self.coefficient(m), order)*T**m for m in range(1, L+1))


@cache
def bernstein(n, order):
    """Supremum bound for the order-th derivative of He_n(z)/z on [0, 2.1]."""
    assert n % 2 == 1
    d = n-1-order
    if d < 0:
        return F(0)

    def hermite(k):
        if (n-k) % 2:
            return 0
        h = (n-k)//2
        return F(factorial(n), (-2)**h * factorial(h) * factorial(k))

    a = [hermite(k+order+1)*comb(k+order, order)*factorial(order)*F(21, 10)**k
         / comb(d, k) for k in range(d+1)]
    return max(abs(sum(comb(j, k)*a[k] for k in range(j+1))) for j in range(d+1))


def quotient_derivatives(global_bounds):
    return [sum(c*T**m*bernstein(i+1, order) for m in range(1, L+1)
                for i, c in global_bounds.coefficient(m).items())
            for order in range(4)]
