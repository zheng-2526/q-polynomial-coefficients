"""Exact width test and finite verification.  Only the standard library is used.

    python -B widths.py 32 17 132
    python -B widths.py --examples
    python -B widths.py --verify

The public functions critical_widths(m, s) and guaranteed(m, s, d) require
m >= 31 and 0 <= s <= m.  They have no dependency on precomputed data.
"""

import argparse
import hashlib
from itertools import islice
from math import isqrt
from pathlib import Path
from typing import NamedTuple


class Decision(NamedTuple):
    N: int
    J: int
    difference: int
    L: int
    Ls: int


def _natural(x, name):
    if type(x) is not int or x < 0:
        raise ValueError(name + " must be a nonnegative integer")


def _check(ok, *details):
    # This remains active under python -O.
    if not ok:
        raise ArithmeticError(details)


def _fourth(n):
    return n * (n+1) * (2*n+1) * (3*n*n + 3*n - 1) // 30


def _parameters(m, s):
    D = m*m - m*s + s*s
    A = 2*(m**3 + s**3) - m*s*(m+s) + D + 1
    B = _fourth(2*m) + _fourth(2*s) - _fourth(m) - _fourth(s) - _fourth(m+s) + 1
    num, den = 4*(5*A*A + 2*B)**2, 75*A**3  # 4 Y^2
    N = (isqrt(num // den) + 1) // 2
    H = isqrt((3*A) // 4)
    _check(den*(2*N-1)**2 <= num < den*(2*N+1)**2, "N", m, s)
    _check(4*H*H <= 3*A < 4*(H+1)**2, "H", m, s)
    return D, A, N, H


def _step(old, p, spacing, degree):
    """Multiply by (1+q^p)(1-q^(2p-1))/(1-q^spacing), then reflect."""
    count = degree//2 + 1
    a = old[:count]
    a.extend([0]*(count-len(a)))
    first = [x+y for x, y in zip(a, [0]*p + a)]
    out = [x-y for x, y in zip(first, [0]*(2*p-1) + first)]
    for j in range(spacing, count):
        out[j] += out[j-spacing]
    return out + out[(degree-1)//2::-1]


def _row(m, square, last):
    a = square
    yield a
    for s in range(1, last+1):
        a = _step(a, s, m+s, m*m - m*s + s*s)
        yield a


def _coeffs(m, s):
    square = [1]
    for n in range(1, m+1):
        square = _step(square, n, n, n*n)
    if s == 0 or s == m:
        return square
    return next(islice(_row(m, square, s), s, None))


def _middle(a, d):
    j = (len(a)-1+d)//2
    # Coefficients outside the support are zero.
    return _at(a, j) + _at(a, j-d) - _at(a, j-1) - _at(a, j-1-d)


def _at(a, j):
    return a[j] if 0 <= j < len(a) else 0


def _decision(D, N, a):
    c = _middle(a, N)
    return Decision(N, (D+N)//2, c, N-1+(c >= 0), N-1+(c > 0))


def critical_widths(m, s):
    """Return (N, J_N, c_N, L, Ls), with c_N the exact signed difference."""
    _natural(m, "m")
    _natural(s, "s")
    if m < 31 or s > m:
        raise ValueError("the one-comparison theorem requires m >= 31 and 0 <= s <= m")
    D, _, N, _ = _parameters(m, s)
    return _decision(D, N, _coeffs(m, s))


def guaranteed(m, s, d):
    """Return two booleans for universal unimodality and its two-mode refinement."""
    _natural(d, "d")
    result = critical_widths(m, s)
    return d <= result.L, d <= result.Ls


# The rest is the proof by finite checking and the command-line interface.
def _power_cap(m):
    n = m**3
    # sqrt(343 n^2) is irrational for n > 0.
    d = isqrt((98*n-isqrt(343*n*n)-1)//162)
    for t in (d, d+1):
        u = 98*n-162*t*t
        _check((u >= 0 and u*u >= 343*n*n) == (t == d), "power floor", m, t)
    return d


def _strict(a, cap, where):
    # g[i] = Delta_{floor(D/2)-i} T.  Check one extra grid value.
    D = len(a)-1
    b = D//2
    K = cap - 2 - D%2
    _check(0 <= K and cap < b, "domain", where, cap)
    g = [a[j]-a[j-1] for j in range(b, b-cap-1, -1)]
    _check(min(g) > 0, "positivity", where, cap)
    least = 0
    for r in range(K+1):
        if g[r+1]*g[least] < g[least+1]*g[r]:
            least = r
        i = K-r
        if g[i+1]*g[least+1] <= g[i]*g[least]:
            raise ArithmeticError(("adjacent test", where, cap, i, least))
    return K+1, (K+1)*(K+2)//2


def _unimodal_equal(a, d):
    # For a reciprocal pair the unshifted lower half is already nondecreasing.
    D = len(a)-1
    for j in range(D//2+1, (D+d)//2+1):
        if _at(a, j)+_at(a, j-d) < _at(a, j-1)+_at(a, j-d-1):
            return False
    return True


def _difference(a, d, j, left=1, right=1):
    return left*(_at(a, j)-_at(a, j-1)) + right*(_at(a, j-d)-_at(a, j-1-d))


def _check_small(m, s, a, N, H, counters):
    if m < 19:
        return
    D = len(a)-1
    # At D+2 and beyond a zero gap gives immediate failure.
    good = [d for d in range(D+2) if _unimodal_equal(a, d)]
    end = good[-1]
    counters[0] += 1
    counters[1] += D+2
    if m >= 23:
        _check(len(good) == end+1, "initial interval", m, s, good)
        _check(all(_middle(a, d) > 0 for d in range(N)), "below N", m, s)
        _check(all(_middle(a, d) < 0 for d in range(N+1, H+1)), "above N", m, s)
    if m >= 29:
        _strict(a, end, (m, s, "equal endpoints"))
    if (m, s) == (28, 4):
        _check(end == 120, "last success", m, s)
    if (m, s) == (22, 8):
        _check(78 not in good and 79 in good, "return", m, s)
    if (m, s) == (20, 6):
        _check(good == list(range(70)), "unequal example", m, s)


def _examples():
    lines = []
    for m, s, expect in [(31, 0, (145, 553, -525085646, 144, 144)),
                         (32, 17, (132, 450, 8872, 132, 132))]:
        got = critical_widths(m, s)
        _check(got == expect, "decision", m, s, got)
        _check(guaranteed(m, s, got.L) == (True, True), "accepted", m, s)
        _check(guaranteed(m, s, got.L+1) == (False, False), "rejected", m, s)
        lines.append(f"m={m} s={s} {got}")
    for args in [(30, 8, 128), (31, 32, 0), (31, -1, 0),
                 (31, 0, -1), (31, 0, 1.0), (31, True, 0)]:
        try:
            guaranteed(*args)
        except ValueError:
            continue
        raise ArithmeticError(("invalid input accepted", args))
    # Exercise the arithmetic tie branch on the synthetic kernel 1+2q+q^2.
    _check(_decision(2, 2, [1, 2, 1]) == (2, 2, 0, 2, 1), "tie convention")

    for m, s, d, j, left, right, expected in [
        (30, 8, 128, 425, 1, 1, (-97543, 14800)),
        (18, 4, 58, 163, 1, 1, (-60,)),
        (16, 6, 42, 119, 1, 1, (-22,)),
        (28, 4, 120, 403, 25092, 25091, (-678740356, 32445)),
        (20, 6, 68, 187, 49, 48, (-4876, 1120)),
        (20, 6, 2, 159, 1000, 1, (-2878195,)),
    ]:
        a = _coeffs(m, s)
        D, A, N, _ = _parameters(m, s)
        actual = tuple(_difference(a, d, j+i, left, right) for i in range(len(expected)))
        _check(actual == expected, "witness", m, s, actual)
        if m == 30:
            _check(N == d and (D+d)//2 == j+1, "one comparison")
        if m == 18:
            _check(d <= isqrt(A//3) == 59 and 2*j <= D+d, "variance witness")
        if m == 16:
            _check(d <= _power_cap(m) == 44 and 2*j <= D+d, "power witness")
        if m == 28 or (m == 20 and d == 68):
            _check(_unimodal_equal(a, d), "equal weights", m, s, d)
        if m == 20 and d == 2:
            _check(D < 2*j <= D+d and 3*d*d <= A, "asymmetry", m, s, d)
        lines.append(f"m={m} s={s} d={d} j={j} weights={left},{right} differences={actual}")

    a = _coeffs(22, 8)
    _check(_parameters(22, 8)[2] == 79 and _middle(a, 78) == -250
           and _middle(a, 80) == 399 and _unimodal_equal(a, 79), "return")
    _check(_parameters(224, 195)[1] == 3*2520**2, "integral endpoint")
    _check((_power_cap(17), _power_cap(18)) == (49, 53), "power caps")
    return lines


def _verify():
    lines = _examples()
    rows = pairs = covered = plus = centers = 0
    variance = [0, 0, 0]
    power = [0, 0, 0]
    small = [0, 0]
    digest = hashlib.sha256()
    square = [1]
    for m in range(1, 270):
        square = _step(square, m, m, m*m)
        if m < 17:
            continue
        for s, a in enumerate(_row(m, square, m)):
            D, A, N, H = _parameters(m, s)
            b = D//2
            _check(len(a) == D+1 and a[0] == 1, "degree", m, s)
            if s == m:
                _check(a == square, "diagonal", m)
            if m < 31:
                _check(3 < N < H < b, "small domain", m, s)
                _check_small(m, s, a, N, H, small)
            else:
                _check(3 < N < H < b-2, "domain", m, s)
                test = _decision(D, N, a)
                L = test.L
                _check(test.Ls == L, "unexpected tie", m, s)
                # The two indices in each difference stay strictly inside [0,D].
                for d in range(H+1):
                    j = (D+d)//2
                    c = (a[j]-a[j-1]) + (a[j-d]-a[j-d-1])
                    if (d <= L and c <= 0) or (d > L and c >= 0):
                        raise ArithmeticError(("center", m, s, d, c))
                closest = (D+H+1)//2
                farthest = (D+H+2)//2
                _check(a[closest]+a[farthest] < a[b], "height", m, s)
                num_rows, num_pairs = _strict(a, L, (m, s, "transition"))
                pairs += 1
                plus += int(test.difference > 0)
                centers += H+1
                rows += num_rows
                covered += num_pairs
                digest.update(f"{m},{s},{N},{H},{L}\n".encode("ascii"))

            if m < 180:
                if m < 19:
                    counters, cap = power, _power_cap(m)
                else:
                    counters, cap = variance, isqrt(A//3)
                    _check(3*cap**2 <= A < 3*(cap+1)**2, "variance floor", m, s)
                # The transition triangle includes the complete smaller one.
                if m >= 31:
                    _check(cap <= L, "nested triangles", m, s)
                    n = cap-1-D%2
                    count = n*(n+1)//2
                else:
                    n, count = _strict(a, cap, (m, s, "uniform"))
                counters[0] += 1
                counters[1] += n
                counters[2] += count

    lines += [
        "smaller rows, m=19..30: pairs={} equal widths={}".format(*small),
        "power, m=17..18: pairs={} rows={} ordered={}".format(*power),
        "variance, m=19..179: pairs={} rows={} ordered={}".format(*variance),
        f"transition, m=31..269: pairs={pairs} at_N={plus} below_N={pairs-plus}",
        f"transition: centers={centers} rows={rows} ordered={covered}",
        "sha256(m,s,N,H,L LF): " + digest.hexdigest(),
    ]
    return lines


def _main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument("--verify", action="store_true", help="recompute all finite cases")
    actions.add_argument("--examples", action="store_true", help="run just the examples")
    parser.add_argument("integers", metavar="n", type=int, nargs="*", help="m s [d]")
    args = parser.parse_args()
    if args.verify or args.examples:
        if args.integers:
            parser.error("omit m s [d] in a verification run")
        lines = _verify() if args.verify else _examples()
        print("\n".join(lines))
        if args.verify:
            reference = Path(__file__).with_name("expected.txt").read_text(encoding="ascii")
            _check(lines == reference.splitlines(), "expected.txt disagrees")
        return
    if len(args.integers) not in (2, 3):
        parser.error("supply m s [d], --examples or --verify")
    m, s, *width = args.integers
    try:
        if width:
            _natural(width[0], "d")
        result = critical_widths(m, s)
    except ValueError as error:
        parser.error(str(error))
    print(result)
    if width:
        print("All products unimodal:", width[0] <= result.L)
        print("All products unimodal with at most two modes:", width[0] <= result.Ls)


if __name__ == "__main__":
    _main()
