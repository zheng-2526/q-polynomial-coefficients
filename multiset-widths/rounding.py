"""Exact arithmetic for the asymptotic width rule. See README.md for its scope."""
import argparse
from fractions import Fraction as Q
import json
from math import comb, isqrt, lcm
import sys


def data(sizes):
    if len(sizes) < 2 or any(not isinstance(x, int) or x < 1 for x in sizes):
        raise ValueError("provide at least two positive integer sizes")
    rest = list(sizes)
    n = max(rest)
    rest.remove(n)
    k = sum(rest)
    if k < 4:
        raise ValueError("the reference spline requires K >= 4")
    v = [j for size in rest for j in range(1, size+1)]
    p, s4, s6 = [sum((n+i)**r - j**r for i, j in enumerate(v, 1))
                 for r in (2, 4, 6)]
    a = -Q(6*s4, 5*p*p)
    b = Q(48*s6, 7*p**3)
    beta = -a/3 - a*a/3 + 11*b/120 - Q(2, 5*k) - Q(26, 175*k*k)
    degree = ((n+k)**2 - sum(x*x for x in sizes)) // 2
    return n, k, p, beta, degree, v


def sign(x):
    return (x > 0) - (x < 0)


def radical(a, b, m):
    """Sign of a + b sqrt(m) with m > 0."""
    if not a or not b or sign(a) == sign(b):
        return sign(a or b)
    return sign(a) * sign(a*a - m*b*b)


def compare(k, p, beta, d, alpha=Q(0)):
    """Sign of d - Y - alpha/sigma, even if the radicals are dependent."""
    m, n = 3*k, 3*p

    def sgn(x):
        a, b, c, e = x      # 1, sqrt(m), sqrt(n), sqrt(m)*sqrt(n)
        r, s = radical(a, b, m), radical(c, e, m)
        if not r or not s or r == s:
            return r or s
        return r * radical(a*a + m*b*b - n*(c*c + m*e*e), 2*(a*b - n*c*e), m)

    def mul(x, y):
        a, b, c, e = x
        f, g, h, i = y
        return (a*f + m*b*g + n*(c*h + m*e*i), a*g + b*f + n*(c*i + e*h),
                a*h + c*f + m*(b*i + e*g), a*i + b*h + c*g + e*f)

    def power(x, exponent):
        result = (1, 0, 0, 0)
        while exponent:
            if exponent & 1:
                result = mul(result, x)
            exponent //= 2
            if exponent:
                x = mul(x, x)
        return result

    terms = Q(k, 2), -Q(alpha)/p - Q(beta)/6, Q(d, 6*p)
    scale = lcm(*(t.denominator for t in terms))
    a, b, e = [int(scale*t) for t in terms]
    if sgn((0, b, 0, e)) <= 0:
        return -1
    if sgn((a - k*scale, b, 0, e)) >= 0:  # exclude the support endpoint
        return 1
    z = [0] * 4
    for j in range(k+1):
        x = (a - j*scale, b, 0, e)
        if sgn(x) <= 0:
            break
        c = (-1)**j * comb(k, j)
        z = [u + c*v for u, v in zip(z, power(x, k-3))]
    return sgn(z)


def inflection_box(k, bits):
    """Dyadic bounds for the unscaled distance w from K/2 to the right root."""
    weights = [(-1)**j * comb(k, j) for j in range(k//2+1)]

    def sample(w, scale):
        # Use reflection to evaluate on the left half. At the outer
        # endpoint return the one-sided interior sign instead of zero.
        x = k*scale//2 - w
        if x <= 0:
            return 1, 0
        f = slope = 0
        for j, c in enumerate(weights):
            y = x - j*scale
            if y <= 0:
                break
            u = c * y**(k-4)
            f += u*y
            slope -= (k-3)*u
        return f, slope

    b = min(25, bits)
    scale = 1 << b
    left, right = 0, k*scale//2
    while True:
        while right - left > 1:
            mid = (left + right)//2
            s = sample(mid, scale)[0]
            if s < 0:
                left = mid
            elif s > 0:
                right = mid
            else:
                left = right = mid
        if b == bits or left == right:
            return Q(left, scale), Q(right, scale)
        # Newton only proposes a shorter bracket. Verify both signs or bisect.
        new = min(bits, 2*b - 6)
        factor = 1 << (new - b)
        f, slope = sample(left, scale)
        left, right, scale, b = left*factor, right*factor, scale*factor, new
        if slope:
            guess = left - (f*factor // slope)
            lo, hi = max(left, guess-2), min(right, guess+2)
            if lo <= hi and sample(lo, scale)[0] <= 0 <= sample(hi, scale)[0]:
                left, right = lo, hi


def floor_y(k, p, beta):
    """Enclose Y first. Any ambiguous integer is tested by the exact comparator."""
    bits = p.bit_length()//2 + k.bit_length() + 12
    scale = 1 << bits

    def square_root(b):
        z = isqrt((p << (2*bits)) // b)
        return [Q(z, scale), Q(z+1, scale)]

    w = inflection_box(k, bits)
    u, v = square_root(k), square_root(3)
    if beta < 0:
        v.reverse()
    lo, hi = [(2*w[i]*u[i] + beta*v[i]) // 1 for i in (0, 1)]
    while lo < hi:
        mid = (lo+hi+1)//2
        if compare(k, p, beta, mid) <= 0:
            lo = mid
        else:
            hi = mid - 1
    return lo


def numerators(k):
    """Rows [t^r] product_{i=1}^k (1+t*q^i), coefficients low to high."""
    rows = [[1]]
    for i in range(1, k+1):
        rows.append([])
        for r in range(i, 0, -1):
            a, b = rows[r], rows[r-1]
            a.extend([0] * (len(b) + i - len(a)))
            for j, x in enumerate(b):
                a[i+j] += x
    return rows


def section(poly, exponents, index, mask):
    """Coefficient of poly / product(1-q^v), reduced modulo mask + 1."""
    if index < 0:
        return 0
    if max(exponents) == 1:  # optional shortcut for singleton minor classes
        r = len(exponents) - 1
        weight = comb(index+r, r)
        total = 0
        for j, c in enumerate(poly):
            total += c * weight
            if j == index:
                break
            weight = weight * (index-j) // (index-j+r)
        return total & mask
    a = poly[:]
    while index:
        new = []
        for v in exponents:
            length = len(a)
            a.extend([0] * v)
            s = 1 if v % 2 else -1
            for j in range(length-1, -1, -1):
                a[j+v] = (a[j+v] + s*a[j]) & mask
            new.extend([v] if v % 2 else [v//2, v//2])
        a = a[index % 2::2]
        exponents = new
        index //= 2
    return a[0] if a else 0


def difference(params, d, force_sections=False):
    n, k, _, _, degree, v = params
    den = v[:]
    den.remove(1)
    middle = (degree+d)//2
    if degree <= 16*k*k and not force_sections:
        # Short rows: form (1-q)M by truncating in degree D+1.
        row = [1] + [0]*(degree+1)
        for v in range(n+1, n+k+1):
            for j in range(degree+1, v-1, -1):
                row[j] -= row[j-v]
        for v in den:
            for j in range(v, degree+2):
                row[j] += row[j-v]
        return sum(row[j] for j in (middle, middle-d) if 0 <= j <= degree+1)
    modulus = 1 << (3 + k*(n+k).bit_length())
    mask = modulus - 1
    rows = numerators(k)
    total = 0
    for j in (middle, middle-d):
        for r, row in enumerate(rows):
            index = j - n*r
            if index < 0:
                break
            total += (-1)**r * section(row, den, index, mask)
    return ((total + modulus//2) & mask) - modulus//2


def solve(sizes, audit=False):
    params = data(sizes)
    n, k, p, beta, degree, _ = params
    h = floor_y(k, p, beta)
    d = h + 1
    odd = (degree+d) % 2
    lo, hi = Q(1, 5) + Q(odd, 4), Q(1, 4) + Q(odd, 4)
    if compare(k, p, beta, d, lo) <= 0:
        region = "at or below lower"
    elif compare(k, p, beta, d, hi) >= 0:
        region = "at or above upper"
    else:
        region = "inside"
    test = region == "inside"
    z = difference(params, d) if test or audit else None
    weak = (z >= 0) if test else region == "at or below lower"
    strict = (z > 0) if test else region == "at or below lower"
    agrees = None if test or z is None else (weak, strict) == (z >= 0, z > 0)
    scope = "Conditional on sufficiently large K. No numerical cutoff."
    if agrees is False:
        scope = ("The screen and the exact difference disagree. "
                 "The asymptotic rule does not apply to this input.")
    return dict(scope=scope, sizes=sizes, K=k, N=n+k, floor_Y=h, candidate=d,
                J=(degree+d)//2, eta="1" if odd else "1/2",
                window=[str(lo), str(hi)], position=region, delta=z,
                screen_agrees_with_delta=agrees,
                conditional_max_W=None if agrees is False else h+int(weak),
                conditional_max_S=None if agrees is False else h+int(strict))


def parse_size(s):
    if s[:2].lower() in ("0x", "0b"):
        base = 16 if s[1].lower() == "x" else 2
        if len(s) > 2 and all(c.lower() in "0123456789abcdef"[:base] for c in s[2:]):
            return int(s, base)
    elif s and s.isascii() and s.isdigit():
        n = 0
        for i in range(0, len(s), 9):
            block = s[i:i+9]
            n = n * 10**len(block) + int(block)
        return n
    raise ValueError("expected decimal, 0x hexadecimal or 0b binary sizes")


def encode(obj):
    if isinstance(obj, int) and obj.bit_length() > 1024:
        return hex(obj)
    if isinstance(obj, (tuple, list)):
        return [encode(x) for x in obj]
    if isinstance(obj, dict):
        return {k: encode(x) for k, x in obj.items()}
    return obj


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sizes", nargs="*")
    parser.add_argument("--stdin", action="store_true", help="read sizes from standard input")
    parser.add_argument("--audit", action="store_true", help="evaluate delta even outside the window")
    args = parser.parse_args()
    if args.stdin and args.sizes:
        parser.error("use positional sizes or --stdin")
    words = sys.stdin.read().split() if args.stdin else args.sizes
    try:
        result = solve([parse_size(s) for s in words], args.audit)
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps(encode(result), indent=2))
