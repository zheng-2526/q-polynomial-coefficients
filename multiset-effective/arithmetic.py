"""Shared constants and rational upper bounds. All decimals are exact strings."""

from fractions import Fraction as F
from functools import cache
from math import isqrt

K = 128
T = F(1, K)
L = 12
WINDOWS = {1: (F(1, 5), F(1, 4)), 2: (F(9, 20), F(1, 2))}
PI_LO, PI_HI = F(157, 50), F(22, 7)


def upper_root(x):
    """Strict upper bound for sqrt(x) at a mesh of 10^(-16)."""
    assert isinstance(x, (int, F)) and x >= 0
    return F(1 + isqrt(int(x * 10**32)), 10**16)


@cache
def exp_neg(x):
    """Strict upper bound for exp(-x) by the positive Taylor sum at x/256."""
    assert isinstance(x, (int, F)) and x >= 0
    v = F(x, 256)
    p = F(1)
    for j in range(20, 0, -1):
        p = 1 + p * v / j
    return F(10**72 // p**256 + 1, 10**72)


def elementary():
    """Verify the elementary inequalities used outside the main certificates."""
    # Machin's identity and two alternating-series brackets.
    def atan_pair(q):
        terms = [F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(9)]
        return sum(terms[:-1]), sum(terms)

    a, b = atan_pair(5)
    c, d = atan_pair(239)
    assert PI_LO < 16*a - 4*d < 16*b - 4*c < PI_HI
    assert 2 / PI_LO < F(4, 5)**2
    assert (1 + T)*(2 + T)/6 < F(17, 50)
    assert K**3 > 36*240**2

    # e^x < cap follows from a rational lower bound for e^(-x).
    def exp_below(x, cap):
        # For x >= 0, exp(-x) >= (1 - x/m)^m, m > x.
        m = 256
        assert 0 <= x < m and cap * (1 - x/m)**m > 1

    exp_below(F(13, 12), 3)
    exp_below(F(9, 50) + F(25, 41), F(9, 4))
    assert F(1, 32) < F(9, 50)**2
    assert (3*PI_HI/K)**2/6 < F(".001")
    assert 1 / (F(".999")*(1+PI_LO)) < F(1, 4)
    assert 1 / (F(".999")*PI_LO) < F(13, 40)
    assert 1 / (F(".999")*2*PI_LO) < F(1, 6)
    assert PI_HI**2/(3*32**2) < F(1, 256)
    assert PI_HI/F(31, 32) < F("3.3") and PI_HI**2/2 < 5
    assert PI_LO**2 > 9 and PI_HI**2 < 12
    assert 5*T/8 + F(1, 8) + T/24 + 5*T**4/24 < 2

    # Gaussian signs and slopes on either side of 1.
    a, b = F(".97"), F("1.03")
    m = 256
    for z in (a, b, F(2)):
        assert abs(1-z*z) * (1-z*z/(2*m))**m > F(".03")
    assert a*(3-b*b)*(1-b*b/(2*m))**m > F("1.10")
    assert b*(3-a*a)*exp_neg(a*a/2) + F(".031") < F("1.5")
    assert F(".004") / (6*F("1.5")) > F(1, 2500)
    exp_below(F("1.01")**2/2, F(2))
    z = F("2.1")
    exp_below(z*z/2, F(10))
    assert (1+z*z)*10 < 55 and (z**3 + 3*z)*10 < 156
    assert (10 + 63 + 165 + 156)*F(12, 10**7) < F(".001")
    u, v, w = (F(x, 987) for x in (23, 28, 43))
    assert v + u*u < F(".03")
    assert w + 3*u*v + 2*u**3 < F(".05") < 2/z**3
    assert 1 - F(1, 8*240**2) - F(".003") > F(".99")
    assert 2*(exp_neg(F("1.99")**2/2) + F(".003")) < F(".30")
    print("Elementary bounds on constants, Gaussian signs and derivatives verified.")
