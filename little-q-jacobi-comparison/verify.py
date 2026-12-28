"""Exact checks for the examples in comparison.tex. Python 3.9+, no packages."""

from fractions import Fraction as Q
from math import isqrt


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def neg_log(q, terms=64):
    """Strict rational bounds on -log(q) for rational 0 < q < 1."""
    require(0 < q < 1 and terms > 0, "log domain")
    z = (1 - q) / (1 + q)
    value = sum(2 * z ** (2 * j + 1) / (2 * j + 1) for j in range(terms))
    tail = 2 * z ** (2 * terms + 1) / ((2 * terms + 1) * (1 - z * z))
    return value, value + tail


def quadratic(q, A, w):
    """Return b,c for 1 - b*X + c*X**2, with w = (-log q)*W."""
    T = A - w
    b = (1 + q) * (1 - T * q) / (q * (1 - A))
    c = (1 - T * q) * (1 - T * q**2) / (q * (1 - A) * (1 - A * q))
    require(b > 0 and c > 0 and b * b > 4 * c, "two positive simple roots")
    return b, c


def values(poly, x):
    b, c = poly
    return 1 - b * x + c * x**2, -b + 2 * c * x


def reversals():
    q, A, w1, w2 = Q(3, 4), Q(1, 100), Q(1, 3), Q(25, 224)
    rho = q * (1 + q**2) / (1 + q)
    require(2 * w2 / w1 == rho == Q(75, 112), "weight ratio")
    require(rho**2 < q**2 * Q(6, 7), "K1 exceeds K2")
    z = Q(71, 72)
    f, df = values(quadratic(q**2, A, w1), z**2)
    g, _ = values(quadratic(q, A, w2), z)
    require(f > 0 and df > 0 and g < 0, "two-base separation")
    print(f"Two bases, rho = {rho}. P_L(z^2) = {f}, P_L'(z^2) = {df}, P_R(z) = {g}")

    q, w, z, s = Q(1, 2), Q(1, 2), Q(27, 28), Q(5, 96)
    f, df = values(quadratic(q, A, w), z)
    require(f > 0 and df > 0 and z**96 < q**5, "left endpoint separation")
    rho = q * (1 + q) / 2
    lo, hi = neg_log(q, 2)
    require(lo == Q(56, 81) and hi < Q(3, 4), "log 2 bounds")
    a, b = Q(1, 4), Q(243, 896)
    require(a < w * rho / hi and w * rho / lo == b, "endpoint weight")
    require(2 * a + A - 2 * (1 - A) * s > 0, "endpoint monotonicity")
    B = (1 - A) ** 2 * s * (s - 1) - 2 * (1 - A) * (b + A) * s + b * (b + A)
    require(B < 0, "right endpoint separation")
    print(f"Meixner, rho = {rho}. P(z) = {f}, P'(z) = {df}, B(s*,243/896) = {B}")


def critical_bases():
    # At q = exp(-tau_n), multiplier * (-log q) = 1.
    for n, a in ((2, 14530385), (3, 21421424), (4, 26836748),
                 (7, 37891418), (10, 44849492), (100, 78206970)):
        for side in (0, 1):
            q = Q(a + side, 10**8)
            multiplier = (2 * q * n * (1 - q ** (n - 1))
                          / ((1 - q**2) * (n - 1) * (1 - q**n)))
            lo, hi = neg_log(q)
            require(multiplier * hi < 1 if side == 0 else multiplier * lo > 1,
                    f"critical endpoint n={n}, side={side}")
        print(f"n = {n:3d}    0.{a:08d} < exp(-tau_n) < 0.{a+1:08d}")


def row_ratios():
    """For (q^2,q) use H_k(q^2)/H_k(q) = (1+q^k)/2, including k=0."""
    count = passed = 0
    for q in [Q(k, 29) for k in range(1, 29)] + [Q(3, 4)]:
        H = [(1 + q**k) / 2 for k in range(26)]
        for n in range(2, 26):
            rows = [q ** (2 * n - j - 1) * H[j] / (H[n-j] * H[n-j+1])
                    for j in range(1, n + 1)]
            ratio = rows[-2] / rows[-1]
            require(all(a <= ratio * b for a, b in zip(rows, rows[1:])),
                    "adjacent row bound")
            test = q**n <= (1 - q) / (1 + q)
            require((ratio <= 1) == test == (max(rows) == rows[-1]), "scalar test")
            if q == Q(3, 4):
                require(test == (n >= 7), "degree switch")
            count += 1
            passed += int(test)
    print(f"Scalar test on {count} pairs (q,n). True {passed}, false {count-passed}")
    print("q = 3/4. First passing degree among n >= 2 is 7")


def root_interval(poly, i):
    """Enclose the i-th root in descending X order using a dyadic square root."""
    b, c = poly
    D = b * b - 4 * c
    scale = 2**192
    k = isqrt(D.numerator * scale**2 // D.denominator)
    lo, hi = Q(k, scale), Q(k + 1, scale)
    require(0 < lo**2 <= D < hi**2, "square root bounds")
    if i == 1:
        return (b + lo) / (2 * c), (b + hi) / (2 * c)
    return 2 / (b + hi), 2 / (b + lo)


def degree_two():
    # h^2 = 2q/(1+q) makes both sharp factors rational.
    forward = backward = 0
    for h in (Q(1, 3), Q(1, 2), Q(3, 4), Q(9, 10), Q(19, 20), Q(39, 40)):
        q = h**2 / (2 - h**2)
        for i, rho in enumerate((q * h, q * (1 + q**2) / (1 + q)), 1):
            for A in (Q(0), Q(1, 100), Q(1, 2), Q(19, 20)):
                for w in (Q(1, 100), Q(1, 2), Q(2)):
                    # t1 = 2*t2, so w2 = w1*rho/2.
                    left, _ = root_interval(quadratic(q**2, A, w), i)
                    _, right = root_interval(quadratic(q, A, w * rho / 2), i)
                    require(left > right**2, "comparison at the sharp factor")
                    forward += 1
            w, smaller = Q(1, 10**12), rho * Q(999999, 1000000)
            for A in (Q(0), w**4):
                _, left = root_interval(quadratic(q**2, A, w), i)
                right, _ = root_interval(quadratic(q, A, w * smaller / 2), i)
                require(left < right**2, "reversal at reduced factor")
                backward += 1
    print(f"Degree two. Strict comparisons {forward}, reversals at 0.999999 times the factor {backward}")


if __name__ == "__main__":
    reversals()
    critical_bases()
    row_ratios()
    degree_two()
    print("All exact checks passed.")
