"""Exact small examples for Sparse critical ties. Run with Python 3.10+."""

from fractions import Fraction
from math import isqrt
from pathlib import Path


def check(condition, data):
    if not condition:
        raise ArithmeticError(data)


def kernel(m, s):
    """Expand the five factorials through degree D after cancelling factors."""
    degree = m*m - m*s + s*s
    powers = [0] * (2*m + 1)
    for end, sign in ((2*m, 1), (2*s, 1), (m, -1), (s, -1), (m+s, -1)):
        for j in range(1, end + 1):
            powers[j] += sign
    check(sum(powers) == 0, (m, s, "uncancelled powers of 1-q"))
    a = [1] + [0] * degree
    for j, exponent in enumerate(powers):
        for _ in range(abs(exponent)):
            if exponent > 0:
                for k in range(degree, j - 1, -1):
                    a[k] -= a[k-j]
            else:
                for k in range(j, degree + 1):
                    a[k] += a[k-j]
    check(a == a[::-1], (m, s, "reciprocity"))
    return a


def critical(m, s):
    """Return B2, B4 and the integer nearest to Z, rounding halves up."""
    def power_sum(k, n):
        return sum(j**k for j in range(1, n+1))

    def B(k):
        return (power_sum(k, 2*m) + power_sum(k, 2*s) - power_sum(k, m)
                - power_sum(k, s) - power_sum(k, m+s) + 1)

    b2, b4 = B(2), B(4)
    four_z_sq = Fraction(4 * (5*b2**2 + 2*b4)**2, 75*b2**3)
    n = (isqrt(int(four_z_sq)) + 1) // 2
    check((2*n-1)**2 <= four_z_sq < (2*n+1)**2, (m, s, n))
    return b2, b4, n


def difference(a, d):
    def coeff(j):
        return a[j] if 0 <= j < len(a) else 0

    j = (len(a) - 1 + d) // 2
    return coeff(j) + coeff(j-d) - coeff(j-1) - coeff(j-d-1)


def limit(m, K):
    """Certify floor(K * sqrt(m**3 * log(m))) for the examples below."""
    def log_bounds(z):
        # 1 <= z <= 2. Bound the tail of 2*atanh(r) by a geometric sum.
        r = Fraction(z-1, z+1)
        lower = 2 * sum(r**j / j for j in range(1, 24, 2))
        return lower, lower + 2*r**25 / (25*(1-r*r))

    h = m.bit_length() - 1
    bounds = zip(log_bounds(2), log_bounds(Fraction(m, 2**h)))
    lo, hi = [isqrt(int(K*K*m**3 * (h*u + v))) for u, v in bounds]
    check(lo == hi, (m, K, "window endpoint undecided"))
    return lo


def main():
    lines = []
    a = kernel(31, 0)
    b2, b4, n = critical(31, 0)
    cap = limit(31, 3)
    check((b2, b4, n, cap) == (60544, 178299136, 145, 959), "parameters")
    check(a[:8] == [1, 1, 2, 3, 5, 7, 11, 15], "initial coefficients")
    check(Fraction(280, 81) - Fraction(1, 31) > Fraction(957**2, 9*31**3),
          "logarithm bound")
    lines.append(f"m=31 s=0 K=3 D={len(a)-1} upper_shift={cap}")
    lines.append(f"B2={b2} B4={b4} N={n} c_N={difference(a, n)}")
    lines.append("coefficients 0..7 " + " ".join(map(str, a[:8])))
    for h in (2, 4, 6):
        d = len(a) - 1 - 2*h
        value = difference(a, d)
        check(n < d <= cap and value == 2*a[h]-a[h-1]-a[h+1] == 0, (h, d))
        lines.append(f"h={h} d={d} c_d={value}")

    # Count each (m,s,d) once per window, including ties in the central gap.
    pairs = ties = 0
    counts = {K: [0, 0, 0] for K in (1, 2, 3)}
    for m in range(31, 41):
        caps = {K: limit(m, K) for K in counts}
        for s in range(m+1):
            a = kernel(m, s)
            degree = len(a) - 1
            n = critical(m, s)[2]
            pairs += 1
            ties += difference(a, n) == 0
            zeros = [d for d in range(caps[3]+1) if difference(a, d) == 0]
            for K, cap in caps.items():
                hits = [d for d in zeros if d <= cap]
                counts[K][0] += len(hits)
                counts[K][1] += sum(d >= degree+4 for d in hits)
                counts[K][2] += len(hits) >= 2
    lines.append(f"m=31..40 pairs={pairs} critical_ties={ties}")
    for K, (total, gap, multiple) in counts.items():
        lines.append(f"K={K} triples={total} gap_triples={gap} "
                     f"pairs_with_multiple_ties={multiple}")
    print(*lines, sep="\n")
    expected = Path(__file__).with_name("expected.txt").read_text(encoding="ascii")
    check(lines == expected.splitlines(), "output differs from expected.txt")


if __name__ == "__main__":
    main()
