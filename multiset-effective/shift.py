"""Interval bounds and monomial differences for the shifted polynomials."""

from math import prod

from arithmetic import F, L, T
from central import Majorants, collect
from algebra import base, shifted, transform, gap, spline_series


def absolute(params, poly, diff=False):
    """Positive monomial bound or its analogue for the difference divided by r."""
    def value(key):
        return prod(params.upper(j) for j in key)

    def change(key):
        if 1 in key:
            assert key[0] == 1
            return value(key[1:])
        return sum(params.change(j)*value(key[:i]) for i, j in enumerate(key))
    rule = change if diff else value
    return sum(abs(c)*rule(key) for key, c in poly.items())


def shape_box(lo, hi, v, w):
    """Intervals for r and R_2,...,R_13 for a rectangle in (a,s_*)."""
    m0, m1 = min(lo, 1-hi), min(hi, 1-lo)
    lower = (1+lo+lo**2-m1**2*w)/3
    upper = min(F(1), (1+hi+hi**2-m0**2*v)/3+T)
    assert 0 < lower <= upper
    x = [None, ((1-hi)**2/upper, (1-lo)**2/lower)]
    for j in range(2, L+2):
        def avg(a):
            return sum(a**i for i in range(2*j+1))/(2*j+1)
        left = max(F(1), (avg(lo)-m1**(2*j)*w/(2*j+1))/upper**j)
        right = (avg(hi)+T-m0**(2*j)*v**j/(2*j+1))/lower**j
        x.append((left, right))
    assert all(0 < p <= q for p, q in x[1:])
    return x


def on_box(g, box):
    def radius(poly):
        lo = hi = 0
        for key, c in poly.items():
            left = prod(box[j][0] for j in key)
            right = prod(box[j][1] for j in key)
            lo += c*(left if c > 0 else right)
            hi += c*(right if c > 0 else left)
        return max(abs(lo), abs(hi))
    return sum(radius(g[i])*T**(i-3) for i in range(6, L+1))/box[1][0]


def middle(b, sign):
    """150 boxes, followed by the unbounded N/K region."""
    g = gap(b, sign)
    vals = [on_box(g, shape_box(F(i, 64), F(i+1, 64), F(j, 3), F(j+1, 3)))
            for i in range(50) for j in range(3)]
    region = Majorants(cutoff=F(50, 64))
    vals.append(sum(absolute(region, g[i], True)*T**(i-3) for i in range(6, L+1)))
    return max(vals)


def high(b, sign, continuous=False):
    """Sum of higher powers after substitution, weighted at T = 1/128.

    Combine all degrees above L in the last bin. For differences compute
    the weighted coefficients of p^j and j p^(j-1) d by a product rule.
    """
    params = Majorants(continuous=continuous)
    q = transform(b)
    z = base() if continuous else shifted(b, sign)
    a = [absolute(params, p)*T**i for i, p in enumerate(z)]
    d = [absolute(params, p, True)*T**i for i, p in enumerate(z)]
    powers, changes = [{0: F(1)}], [{}]

    def times(poly, v):
        return [(min(L+1, i+j), c*x) for i, c in poly.items()
                for j, x in enumerate(v) if c*x]

    for _ in range(max(len(row) for row in q)-1):
        changes.append(collect(times(powers[-1], d) + times(changes[-1], a)))
        powers.append(collect(times(powers[-1], a)))
    result = 0
    for i, row in enumerate(q):
        for j, p in enumerate(row):
            if not p:
                continue
            tail = sum(v for k, v in powers[j].items() if i+k > L)
            if continuous:
                result += T**i * absolute(params, p) * tail
            else:
                change = sum(v for k, v in changes[j].items() if i+k > L)
                result += T**i * (absolute(params, p, True)*tail + absolute(params, p)*change)
    return result


def spline_bound():
    return (sum(abs(c)*T**(i-5) for i, c in enumerate(spline_series()) if i >= 5)
            + high(1, 1, continuous=True)/T**5)


def location(b, sign):
    params = Majorants()
    cont = Majorants(continuous=True)
    z = shifted(b, sign)
    distance = sum(absolute(params, p)*T**i for i, p in enumerate(z))
    offset = sum(absolute(params, p, True)*T**(i-1) for i, p in enumerate(z) if i)
    x = F(1, 100)
    derivative = sum(T**(i-1)*j*x**(j-1)*absolute(params, p, True)
                     for i, row in enumerate(transform(b)) for j, p in enumerate(row) if j)
    second = sum(T**i*j*(j-1)*x**(j-2)*absolute(cont, p)
                 for i, row in enumerate(transform(b)) for j, p in enumerate(row) if j >= 2)
    return distance, offset, derivative, second
