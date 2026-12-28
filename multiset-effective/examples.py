"""Dyadic enclosures, exact q-multinomial rows and the K = 55 obstruction."""

from functools import cache
from math import comb, isqrt

from arithmetic import F, WINDOWS


def basic(parts):
    """Cancel a largest class. The examples supply it first."""
    n, *rest = parts
    assert n >= max(rest) and min(rest) >= 1
    den = [j for h in rest for j in range(1, h+1)]
    num = range(n+1, n+len(den)+1)
    return num, den


def parameters(parts):
    num, den = basic(parts)
    k = len(den)
    p, q, s = (sum(u**j-v**j for u, v in zip(num, den)) for j in (2, 4, 6))
    a, b = F(-6*q, 5*p**2), F(48*s, 7*p**3)
    beta = -a/3 - a*a/3 + 11*b/120 - F(2, 5*k) - F(26, 175*k*k)
    assert beta > 0
    return p, beta


def differences(parts):
    """Compute the formal product through degree D using a power-series division."""
    num, den = basic(parts)
    degree = sum(num) - sum(den)
    a = [1] + [0]*degree
    count = F(1)
    for u, v in zip(num, den):
        for j in range(degree, u-1, -1):
            a[j] -= a[j-u]
        for j in range(v, degree+1):
            a[j] += a[j-v]
        count *= F(u, v)
    assert a == a[::-1] and min(a) == 1 and sum(a) == count
    return [x-y for x, y in zip(a+[0], [0]+a)]


def delta(f, d):
    j = (len(f)-2+d)//2
    return sum(f[x] for x in (j, j-d) if 0 <= x < len(f))


def sqrt_pair(q, bits=160):
    a = isqrt((q.numerator << (2*bits))//q.denominator)
    return F(a, 1 << bits), F(a+1, 1 << bits)


@cache
def root(k, bits=160):
    """Bracket R = sqrt(K/3) z^circ by signs of the spline curvature."""
    den = 1 << bits
    factors = [(-1)**j*comb(k, j) for j in range(k+1)]

    def curvature(x):
        return sum(c*max(0, (k-2*j)*den+x)**(k-3) for j, c in enumerate(factors))

    lo, hi = 0, (k-1)*den
    assert curvature(lo) < 0 < curvature(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if curvature(mid) >= 0:
            hi = mid
        else:
            lo = mid
    assert curvature(lo) < 0 <= curvature(hi)
    return F(lo, den), F(hi, den)


def coordinates(parts):
    p, beta = parameters(parts)
    k = sum(parts)-max(parts)
    r = root(k)
    a, b = sqrt_pair(F(p, k)), sqrt_pair(F(p, 3))
    y = tuple(r[i]*a[i] + beta*b[i] for i in (0, 1))
    return y, sqrt_pair(F(12, p))


def interpolation(f, b, d, bits=140):
    """Sinc interpolation of the first differences after removing |sin(pi x)|/pi."""
    degree = len(f)-2
    x = [(degree+1-b+v)/2 for v in d]
    integer = x[0]//1
    assert integer < x[0] <= x[1] < integer+1
    lo = hi = 0
    for j, c in enumerate(f):
        for offset, sign in ((0, 1), (b, (-1)**(b+1))):
            scaled = F(((-1)**(integer+j)*c*sign) << bits)
            endpoints = [scaled/(v+offset-j) for v in x]
            lo += min(endpoints)//1
            hi -= (-max(endpoints))//1
    return F(lo, 1 << bits), F(hi, 1 << bits)


def obstructions():
    parts = (34, 22)
    y, inv = coordinates(parts)
    assert F("122.0012") < y[0] < y[1] < F("122.0059")
    assert 123-y[1] > inv[1]/2
    f = differences(parts)
    assert delta(f, 122) == -6291 and delta(f, 123) == -76723768
    print("K = 22: 122.0012 < Y < 122.0059, delta(122) = -6291.")

    parts = (55, 55)
    y, inv = coordinates(parts)
    f = differences(parts)
    b = 2
    d = [y[i]+WINDOWS[b][0]*inv[i] for i in (0, 1)]
    assert F("338.25") < d[0] <= d[1] < F("338.26") and d[1]*inv[1] < 4
    assert (55**2+336) % 2 == b-1 and delta(f, 336) == 134222928840823703894208
    lo, hi = interpolation(f, b, d)
    assert -612*10**15 < lo <= hi < -611*10**15
    print("K = 55: b = 2, positive at 336 and negative at the lower endpoint.")


def boundary():
    """Two lattice parities times the three regions of the original screen."""
    cases = (
        ((64, 60, 48, 20), 855, 2, "below", 1),
        ((64, 58, 51, 19), 855, 1, "above", -1),
        ((64, 48, 44, 36), 861, 2, "above", -1),
        ((68, 63, 62, 3), 871, 1, "below", 1),
        ((77, 71, 42, 15), 933, 1, "inside", 1),
        ((120, 56, 38, 34), 1221, 2, "inside", 1),
    )
    seen = set()
    for parts, d, b, region, sign in cases:
        assert sum(parts)-max(parts) == 128
        y, inv = coordinates(parts)
        assert d-1 < y[0] < y[1] < d
        lo, hi = (d-y[1])/inv[1], (d-y[0])/inv[0]
        left, right = WINDOWS[b]
        assert {"below": hi < left, "inside": left < lo <= hi < right,
                "above": right < lo}[region]
        f = differences(parts)
        assert (len(f)-2+d) % 2 == b-1
        assert sign*delta(f, d) > 0
        assert delta(f, d-1) > 0 > delta(f, d+1)
        seen.add((b, region))
        print(f"K = 128: {parts}, d0 = {d}, b = {b}, {region}, sign = {sign:+d}.")
    assert len(seen) == 6
