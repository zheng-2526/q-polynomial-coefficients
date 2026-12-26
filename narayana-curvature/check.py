"""Exact finite certificates for the Narayana gap. Python 3.9+, standard library."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from json import dumps, loads
from math import comb, factorial, prod
from pathlib import Path


def require(condition, context):
    if not condition:
        raise ArithmeticError(str(context))


def exact_div(a, b):
    q, r = divmod(a, b)
    require(r == 0, ("division", r))
    return q


def multiply_differences(f, shifts):
    """Multiply a coefficient list by all the factors 1 - q**shift."""
    for shift in shifts:
        new = f + [0] * shift
        for i, coefficient in enumerate(f):
            new[i + shift] -= coefficient
        f = new
    return f


def reconstruct(m, a, b):
    """Recover digits in a large base, then prove the full polynomial identity."""
    top = [2 * m, m + a + b, a + b]
    bottom = [m, a, b, m + a, m + b]
    mass = exact_div(prod(map(factorial, top)), prod(map(factorial, bottom)))
    degree = m * m + 2 * a * b
    v12 = m * m * (2 * m + 1) + 2 * a * b * (m + a + b + 1)

    # Evaluate the original factorial quotient at Q = 256**width.
    width = (mass.bit_length() + 7) // 8

    def factors(lengths):
        return Counter(k for n in lengths for k in range(1, n + 1))

    def evaluate(multiplicities):
        return prod(((1 << (8 * width * k)) - 1) ** count
                    for k, count in multiplicities.items())

    require(sum(top) == sum(bottom), "factorial lengths")
    upper, lower = factors(top), factors(bottom)
    value = exact_div(evaluate(upper - lower), evaluate(lower - upper))
    data = value.to_bytes(width * (degree + 1), "little")
    f = [int.from_bytes(data[i:i + width], "little")
         for i in range(0, len(data), width)]

    # This check does not presume coefficient positivity or a no-carry bound.
    square = list(range(1, m + 1))
    slots = list(range(1, a + 1)) + list(range(m + 1, m + a + 1))
    num = [m + u for u in square] + [b + w for w in slots]
    require(multiply_differences(f, square + slots)
            == multiply_differences([1], num), ("identity", m, a, b))
    require(min(f) > 0 and f == f[::-1] and sum(f) == mass, ("mass", m, a, b))
    centered = sum((2 * i - degree) ** 2 * c for i, c in enumerate(f))
    require(3 * centered == v12 * mass, ("variance", m, a, b))
    return f, v12


@lru_cache(None)
def rectangle(x, y):
    """Independent subset recurrence, in ascending powers."""
    if not x or not y:
        return (1,)
    left = rectangle(x, y - 1) + (0,) * x
    right = (0,) * y + rectangle(x - 1, y)
    return tuple(a + b for a, b in zip(left, right))


def verify_catalan():
    checked = 0
    for m in range(33):
        g = rectangle(m, m)
        # Divide by [m+1] using a moving sum of previous coefficients.
        c = []
        for k, val in enumerate(g):
            c.append(val - sum(c[max(0, k - m):k]))
        deg = m * (m - 1)
        gaps = {1, deg - 1} if m >= 2 else set()
        require(sum(c) * (m + 1) == comb(2 * m, m), ("Catalan mass", m))
        for k, val in enumerate(c):
            if k > deg or k in gaps:
                require(val == 0, ("Catalan zero", m, k))
            else:
                require(val > 0, ("Catalan support", m, k))
            checked += 1
    return checked


def exact_moments(f, a, b):
    """Integer sums S_k of i**k * f[i] * a**i * b**(D-i), for k=0,1,2."""
    s0 = s1 = s2 = 0
    power = 1
    for i in range(len(f) - 1, -1, -1):
        term = f[i] * power
        s0 = a * s0 + term
        s1 = a * s1 + i * term
        s2 = a * s2 + i * i * term
        power *= b
    return s0, s1, s2


def classify(f, v12, stats):
    """Certify both strict inequalities at every position on the lower half.

    Write q_j = exp(-t) for the point of mean j. The mean and variance
    increase with q on (0, 1] for this family. At a rational trial q:
      mean <= j and 24 Var(q) * gap > 1 certify success at q_j,
      mean >= j and 24 Var(q) * gap <= 1 certify failure at q_j
    whenever the gap is positive. Each unresolved test moves to one
    dyadic half-interval. Failure to separate raises an error.
    """
    degree = len(f) - 1
    original_fail, tilted_fail, sign_fail = set(), set(), set()
    pending = []
    for j in range(1, degree // 2 + 1):
        square = f[j] ** 2
        delta = square - f[j - 1] * f[j + 1]
        if delta <= 0:
            sign_fail.add(j)
        if 2 * v12 * delta <= square:
            original_fail.add(j)
            tilted_fail.add(j)
        elif 2 * (v12 - 3 * (degree - 2 * j) ** 2) * delta > square:
            # V >= V_0 - (j-D/2)^2.
            stats["passes_by_symmetry"] += 1
        else:
            pending.append((j, 24 * delta, square))

    def split(tests, lo=0, level=0):
        # All q_j for these tests lie in [lo, lo+1] / 2**level.
        if not tests:
            return
        require(level < 100, ("unseparated", degree, tests))
        stats["dyadic_evaluations"] += 1
        stats["maximum_dyadic_level"] = max(stats["maximum_dyadic_level"], level + 1)
        p, q = 2 * lo + 1, 1 << (level + 1)
        s0, s1, s2 = exact_moments(f, p, q)
        vn, vd = s2 * s0 - s1 * s1, s0 * s0
        require(0 < 12 * vn <= v12 * vd, ("dyadic variance", p, q))
        left, right = [], []
        for test in tests:
            j, numerator, denominator = test
            success = numerator * vn > denominator * vd
            if s1 <= j * s0 and success:
                stats["passes_by_dyadic_bounds"] += 1
            elif s1 >= j * s0 and not success:
                tilted_fail.add(j)
            elif s1 > j * s0:
                left.append(test)
            else:
                right.append(test)
        split(left, 2 * lo, level + 1)
        split(right, 2 * lo + 1, level + 1)

    split(pending)
    return sign_fail, original_fail, tilted_fail


def parameters():
    # The redundant parameter b is set to 0 for the square.
    for m in range(21):
        yield m, 0, 0
    for m in range(11):
        for b in range(1, 11):
            for a in range(1, b + 1):
                yield m, a, b
        for b in (17, 32, 63):
            for a in (1, 2, 3):
                yield m, a, b
    for b in (128, 255, 512):
        yield 2, 1, b


def square_example(m, j):
    f, v12 = reconstruct(m, 0, 0)
    require(tuple(f) == rectangle(m, m), ("square", m))
    l, c, r = f[j - 1:j + 2]
    delta = c * c - l * r
    return dict(m=m, j=j, coefficients=[l, c, r], difference=delta,
                original_product=str(Fraction(v12 * delta, 12 * c * c)))


def certificate():
    data = [square_example(8, 31), square_example(10, 35)]
    require(data[0]["coefficients"] == [515, 519, 526], data[0])
    require(data[1]["coefficients"] == [2761, 2994, 3246], data[1])
    require(data[1]["original_product"] == "53375/1494006", data[1])
    stats = Counter()
    farthest = Counter()
    sharp = []
    for m, a, b in parameters():
        f, v12 = reconstruct(m, a, b)
        if a == 0:
            require(tuple(f) == rectangle(m, m), ("recurrence", m))
        if a == 2 and m in (0, 2):
            stats["excluded_triples"] += 1
            for j in range(1, b, 2):
                k = j // 2
                delta = f[j] ** 2 - f[j - 1] * f[j + 1]
                require(12 * delta == -(k + 1) * (k + 2) ** 2 * (k + 3),
                        ("excluded", m, b, j))
                stats["excluded_odd_identities"] += 1
            continue
        stats["included_triples"] += 1
        stats["lower_half_positions"] += (len(f) - 1) // 2
        sign, untilted, tilted = classify(f, v12, stats)
        require(sign <= untilted <= tilted, ("order", m, a, b))
        for label, failures in (("strict_sign", sign),
                                ("original_bound", untilted),
                                ("tilted_bound", tilted)):
            stats[label + "_failures"] += len(failures)
            farthest[label] = max(farthest[label], max(failures, default=0))
        if (m, a) == (2, 1):
            require(f[b:b + 3] == [2 * b, 2 * b + 1, 2 * b + 2], ("sharp", b))
            require(b + 1 not in tilted, ("sharp tilt", b))
            require(2 * (v12 - 12) - (2 * b + 1) ** 2 == 12 * b + 15,
                    ("sharp margin", b))
            sharp.append(b)
    require(stats["lower_half_positions"] == stats["passes_by_symmetry"]
            + stats["passes_by_dyadic_bounds"] + stats["tilted_bound_failures"],
            "incomplete position count")
    return {"sample_counts": dict(stats),
            "maximum_failed_distance_in_sample": dict(farthest),
            "sharp_family_b_checked": sharp,
            "catalan_positions_checked_including_zero_padding": verify_catalan(),
            "necessary_cutoff_examples": data}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true",
                        help="compare with the distributed exact summary")
    args = parser.parse_args()
    result = certificate()
    if args.verify:
        expected = loads(Path(__file__).with_name("results.json").read_text(encoding="utf-8"))
        require(result == expected, "computed summary differs from results.json")
        print("All exact checks passed. The computed summary matches results.json.")
    else:
        print(dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
