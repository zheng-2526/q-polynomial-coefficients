"""The 48 coefficient tests for the signed sum of degrees three to five.

Polynomials here have integer coefficients. A key i + 64*j + 4096*k
means v^i w^j z^k. Check coordinate bounds *before* multiplying.
"""

from functools import lru_cache
from math import comb, lcm

from arithmetic import F, K
from algebra import gap

ONE, V, W, Z = {0: 1}, {1: 1}, {64: 1}, {4096: 1}
DIRECTIONS = (1, 1, 1, -1, 1, 1, 1)  # index 0 is the factor X
MARGIN = F(19, 1000)


def degrees(p):
    return tuple(max(((key >> bits) & 63 for key in p), default=0)
                 for bits in (0, 6, 12))


def add(*polys):
    result = {}
    for p in polys:
        for key, c in p.items():
            result[key] = result.get(key, 0) + c
    return {key: c for key, c in result.items() if c}


def multiply(p, q):
    assert all(x+y < 64 for x, y in zip(degrees(p), degrees(q)))
    if len(p) > len(q):
        p, q = q, p
    result = {}
    for i, a in p.items():
        for j, b in q.items():
            h = i+j
            result[h] = result.get(h, 0) + a*b
    return {key: c for key, c in result.items() if c}


def product(*polys):
    result = ONE
    for p in polys:
        result = multiply(result, p)
    return result


def scale(p, c):
    assert isinstance(c, int)
    return {k: a*c for k, a in p.items() if a*c}


def power(p, n):
    assert n >= 0
    return product(*([p]*n))


def power_sum(m):
    """Backward difference of sum_i c_i x^i equals x^m. Drop the linear term."""
    out = {}
    for k in range(m, -1, -1):
        rest = sum(c*comb(i, k)*(-1)**(i-k+1) for i, c in out.items())
        out[k+1] = (F(int(k == m)) - rest)/(k+1)
    for x in range(m+2):
        assert sum(c*x**i for i, c in out.items()) == sum(j**m for j in range(1, x+1))
    return {i: c for i, c in out.items() if i > 1 and c}


def interval_endpoints(branch):
    """Construct X^j A_j^- and X^j A_j^+ with the two substitutions."""
    coeffs = {j: power_sum(2*j) for j in range(1, 7)}
    u = lcm(4, *(c.denominator for p in coeffs.values() for c in p.values()))
    assert u == 180180
    H = add(ONE, W)
    T0 = add(scale(ONE, K), Z)
    x, d, b = (V, add(ONE, V), V) if branch == 0 else (add(ONE, V), ONE, ONE)
    X = scale(product(d, d, H, T0, T0), u)
    bounds = {0: X}
    for j, poly in coeffs.items():
        # A positive index is a lower endpoint, a negative index an upper.
        for direction in (1, -1):
            out = {}
            for i, c in poly.items():
                assert i != 2 or j == 1
                # ((x+d)^i - x^i)/d, already divided by d.
                ordinary = add(*(scale(product(power(x, r), power(d, i-1-r)), comb(i, r))
                                 for r in range(i)))
                upper_S = direction*c > 0
                if i == 2:
                    # H times the selected bound on S_2/m, multiplied by 2.
                    selected = add(ONE, scale(W, 2)) if upper_S else scale(W, 2)
                    diff = add(scale(multiply(ordinary, H), 2),
                               scale(multiply(b, selected), -1))
                    c /= 2
                else:
                    e = 1 if upper_S else i//2
                    diff = add(multiply(ordinary, power(H, j)),
                               scale(product(power(b, i-1), power(W, e), power(H, j-e)), -1))
                factor = c*u**j
                assert factor.denominator == 1
                term = product(diff, power(d, 2*j+1-i), power(T0, i-1))
                out = add(out, scale(term, int(factor)))
            assert min(out.values()) > 0 and out.get(0, 0) > 0
            bounds[direction*j] = out
    return bounds, T0


def tests():
    cases = [(b, sign, gap(b, sign)[:6]) for b in (1, 2) for sign in (1, -1)]
    weight = max(sum(key) for _, _, g in cases for p in g for key in p)
    assert weight == 10
    checked = 0
    for branch in (0, 1):
        endpoints, T0 = interval_endpoints(branch)

        @lru_cache(256)
        def monomial(factors, h):
            if not factors:
                return power(T0, h)
            point = max(factors, key=abs)
            i = factors.index(point)
            return multiply(monomial(factors[:i]+factors[i+1:], h), endpoints[point])

        def check(terms):
            coeffs = {}
            for factors, h, c in terms:
                key = (tuple(sorted(factors)), h)
                coeffs[key] = coeffs.get(key, F(0)) + c
            denom = lcm(*(c.denominator for c in coeffs.values()))
            p = add(*(scale(monomial(factors, h), int(denom*c))
                      for (factors, h), c in coeffs.items() if c))
            assert all(x <= y for x, y in zip(degrees(p), (20, 10, 22)))
            assert p.get(0, 0) > 0 and min(p.values()) >= 0

        for b, sign, g in cases:
            # A_6 occurs with positive coefficient, so no separate box test.
            sixth = [c for p in g for key, c in p.items() if 6 in key]
            assert len(sixth) == 1 and sixth[0] > 0

            def terms(index):
                for i in range(3, 6):
                    for key, c in g[i].items():
                        delta = sum(key)
                        factors = ([0]*key.count(1) + [1]*(weight-delta)
                                   + [j for j in key if j > 1])
                        assert sum(max(1, j) for j in factors) == weight
                        if index == 0:
                            # Minimum of sign times the rational function.
                            yield [j*DIRECTIONS[j]*sign for j in factors], 5-i, c*sign
                        else:
                            # Lower bound the cleared signed derivative term by term.
                            c *= DIRECTIONS[index]
                            if index == 1:
                                c *= 1-delta
                            else:
                                c *= key.count(index)
                                if c:
                                    factors.remove(index)
                            if c:
                                yield [j if c > 0 else -j for j in factors], 5-i, c
                if index == 0:
                    yield [0]+[sign]*(weight-1), 2, -MARGIN

            for index in range(6):
                check(terms(index))
                checked += 1
        monomial.cache_clear()
    assert checked == 48
    print("Signed orders 3..5: 48 coefficient tests passed, margin >= 19/1000.")
