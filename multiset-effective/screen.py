"""The K = 20 counterexample from [R, Proposition 9].

Use a rational partial-fraction identity for the fixed denominator. The
bit length and the residue are computed from the full signed integer.
"""

from functools import cache
from math import comb, factorial, lcm

from arithmetic import F
from examples import parameters, sqrt_pair


def bracket():
    # Spline curvature on (2,4), up to a positive scalar, in increasing order.
    f = [comb(17, j)*sum((-1)**i*comb(20, i)*(20-2*i)**(17-j) for i in range(12))
         for j in range(18)]
    g = [j*f[j] for j in range(1, 18)]

    def scaled(p, a, h):
        # 2^(h deg p) p(a/2^h)
        v = 0
        for j, w in enumerate(reversed(p)):
            v = a*v + (w << (h*j))
        return v

    bits = 32
    a, b = 2 << bits, 4 << bits
    while b-a > 1:
        c = (a+b)//2
        if scaled(f, c, bits) < 0:
            a = c
        else:
            b = c
    # Newton iteration merely supplies trial endpoints.
    while bits < 55040:
        h = min(2*bits-8, 55040)
        u, v = scaled(f, a, bits), scaled(g, a, bits)
        a = ((a*v-u) << (h-bits))//v
        bits = h
    assert (2 << bits) < a-2 < a+3 < (4 << bits)
    assert scaled(f, a-2, bits) < 0 < scaled(f, a+3, bits)
    return a-2, a+3, 1 << bits


def sizes():
    lo, hi, den = bracket()
    x, y = lo, den
    pp, qq, p, q = 0, 1, 1, 0
    for _ in range(15815):
        a, r = divmod(x, y)
        pp, p = p, a*p+pp
        qq, q = q, a*q+qq
        x, y = y, r
    assert q > 0 and qq > 0 and abs(p*qq-pp*q) == 1
    for z in (lo, hi):
        assert (z*q-p*den)*(z*(q+qq)-(p+pp)*den) < 0
    d, r = divmod(11*p-88*pp, 2)
    n, s = divmod(11*q-88*qq-21, 2)
    assert r == s == 0 and 10**8206 <= n < 10**8207 and d > 0 and d % 2 == 1
    p2, beta = parameters((n, 20))
    assert p2 == 20*n*(n+21) and p2 > 12
    a = sqrt_pair(F(p2*d*d, 12), 128)
    b = sqrt_pair(F(p2*p2, 240), 128)
    left = a[0] - F(hi, den)*b[1] - p2*beta/6
    right = a[1] - F(lo, den)*b[0] - p2*beta/6
    assert 449974394898487011 <= 10**18*left < 10**18*right <= 449974394898487012
    assert 0 < left < right < F(9, 20)
    return n, d


def trim(p):
    while p and not p[-1]:
        p.pop()
    return p


def add(a, b, sign=1):
    p = a.copy() + [0]*max(0, len(b)-len(a))
    for j, v in enumerate(b):
        p[j] += sign*v
    return trim(p)


def multiply(a, b):
    z = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            z[i+j] += x*y
    return trim(z)


def divmod_poly(p, v):
    x = p.copy()
    a = [0]*max(0, len(x)-len(v)+1)
    while len(x) >= len(v):
        k = len(x)-len(v)
        a[k] = F(x[-1])/v[-1]
        for j, c in enumerate(v):
            x[k+j] -= c*a[k]
        trim(x)
    return a, x


def quotient(p, v):
    q, r = divmod_poly(p, v)
    assert not r
    return q


def inverse(poly, mod):
    p, r = mod, divmod_poly(poly, mod)[1]
    a, b = [], [1]
    while r:
        d, s = divmod_poly(p, r)
        p, r = r, s
        a, b = b, add(a, multiply(b, d), -1)
    assert len(p) == 1
    return [F(x)/p[0] for x in a]


def power(poly, e):
    result = [1]
    for _ in range(e):
        result = multiply(result, poly)
    return result


def denominator():
    """Identity for 1/V with denominators (1-q^s)^e. Include (e-1)! in scale."""
    v = [1]
    phi = {}
    for s in range(1, 21):
        p = [1]+[0]*(s-1)+[-1]
        if s > 1:
            v = multiply(v, p)
        for j in range(1, s):
            if s % j == 0:
                p = quotient(p, phi[j])
        phi[s] = p
    assert len(v) == 210
    parts, identity = [], []
    for s in range(1, 21):
        e = sum(j % s == 0 for j in range(2, 21))
        w = power(phi[s], e)
        a = quotient(v, w)
        h = inverse(a, w)
        identity = add(identity, multiply(a, h))
        z = power(quotient([1]+[0]*(s-1)+[-1], phi[s]), e)
        b = multiply(z, h)
        assert len(b) <= e*s
        parts.append((s, e, b))
    assert identity == [1]
    scale = lcm(*(c.denominator*factorial(e-1) for s, e, b in parts for c in b))
    scaled = []
    for s, e, b in parts:
        c = [x*(scale//factorial(e-1)) for x in b]
        assert all(x == int(x) for x in c)
        scaled.append((s, e, [int(x) for x in c]))
    return scale, scaled


def numerator():
    """Subset-sum polynomials grouped by cardinality."""
    u = [[1]]+[[] for _ in range(20)]
    for j in range(1, 21):
        for h in range(j, 0, -1):
            u[h] = add(u[h], [0]*j+u[h-1])
    assert all(sum(p) == comb(20, j) for j, p in enumerate(u))
    return u


@cache
def binomial_numerator(e, h):
    """(e-1)! binom(z-h+e-1,e-1) in increasing powers of z."""
    out = [1]
    for j in range(1, e):
        out = multiply(out, [j-h, 1])
    return out


def at_index(m, u, partials):
    total = 0
    for s, e, b in partials:
        z, c = divmod(m, s)
        p = multiply(b, u)
        assert m >= len(p)-1
        poly = [0]*e
        for h, x in enumerate(p[c::s]):
            if x:
                for i, y in enumerate(binomial_numerator(e, h)):
                    poly[i] += x*y
        value = 0
        for y in reversed(poly):
            value = value*z+y
        total += value
    return total


def obstruction():
    n, d = sizes()
    scale, partials = denominator()
    j = (20*n+d)//2
    value = 0
    for h, u in enumerate(numerator()):
        for index in (j, j-d):
            m = index-h*n
            if m >= 0:
                value += (-1)**h * at_index(m, u, partials)
    diff, rem = divmod(value, scale)
    assert rem == 0 and -(1 << 408844) < diff <= -(1 << 408843)
    assert diff % 1000000007 == 718645296
    print("K = 20: 8207-digit n, odd d0, 0 < sigma(d0-Y) < 9/20.")
    print("delta(d0) is negative, magnitude 408844 bits, residue 718645296 mod 1000000007.")
