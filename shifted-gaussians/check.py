"""Finite sign certificate and separate bounded tests. Python 3.9+, no packages."""
import argparse
import json
from collections import Counter
from itertools import accumulate
from math import comb, lcm
from pathlib import Path


def require(test, *where):
    if not test:
        raise ArithmeticError(where)


def threshold(h):
    # Smara, Zenodo 24805344, Table 1 and Proposition 5.1.
    if 5 <= h <= 14:
        return (1394, 1998, 134, 182, 161, 237, 1089, 756, 624, 490)[h - 5]
    return (24 if h <= 17 else 15 if h <= 35 else 1) * h


def coeff(a, j):
    return a[j] if 0 <= j < len(a) else 0


def in_previous_grid(h, w, d, j):
    """Membership only. solved-conjectures, check_common.py, commit 0f6b401, base cells."""
    if not (5 <= h <= 8 and h * w % 2 == 0):
        return False
    v, parity = j - h * w // 2 - 1, h % 2
    period = lcm(*range(1, h + 1))
    if not 0 <= v < period:
        return False
    for t in (0, 1):
        z, remainder = divmod(w - 2 * v - 1 - 2 * t - parity, 1 + parity)
        if not remainder and 0 <= z < period and d == (w if t == 0 else 2 * v + 2):
            return True
    return False


def certify():
    stats = Counter()
    early, expanded, rows = [], [], []
    for h in range(5, 36):
        f = [1, -1]  # coefficients of (1-q)G(h,0)
        for w in range(1, threshold(h)):
            old = f
            f = old + [0] * h
            for k in range(w, len(f)):
                f[k] += f[k - w]
                if k >= w + h:
                    f[k] -= old[k - w - h]
            if w < h:
                continue
            m, e = divmod(h * w, 2)
            n = w - e
            stats.update(rectangles=1, shifts=w + 1, early_steps=m - 1,
                         triangular_pairs=(n + 1)**2 // 4, comparisons=n)
            g = list(accumulate(f))
            require(g.pop() == 0 and g == g[::-1] and sum(g) == comb(h + w, h), h, w)
            require(f[0] == 1 and f[1] == 0 and min(f[:m+1]) == 0, h, w)
            for j in range(2, m + 1):
                if f[j] == 0:
                    early.append([h, w, j])
                    for d in range(1, w + 2):
                        require(coeff(f, j - d) > 0, h, w, d, j)
                        stats['early_repairs'] += 1
            c = f[m-w:m+1][::-1]
            if e:
                require(f[m + 1] == 0 and min(c) > 0, h, w)
                stats['odd_bridges'] += w + 1
            # Strict form of the solved-conjectures comparison (triangle.md, eq. 1).
            failures = sum(c[t] <= c[min(t - 1, n - t)] for t in range(1, n + 1))
            if not failures:
                continue
            expanded.append([h, w, failures])
            for d in range(1, w + 2):
                for j in range(m + 1, (h * w + d) // 2 + 1):
                    stats['expanded_steps'] += 1
                    delta = f[j] + coeff(f, j - d)
                    if delta > 0:
                        continue
                    a, b, c0 = [coeff(g, i) + coeff(g, i-d) for i in range(j-2, j+1)]
                    require(c0 - b == delta, h, w, d, j)
                    if delta < 0:
                        require(e == d % 2 == 0 and 2 * j == h * w + d and c0 > a,
                                h, w, d, j)
                    rows.append([h, w, d, j, a, b, c0, in_previous_grid(h, w, d, j)])
    drops = [r for r in rows if r[6] < r[5]]
    ties = [r for r in rows if r[6] == r[5]]
    stats.update(expanded_rectangles=len(expanded), drops=len(drops), ties=len(ties),
                 previous_grid_drops=sum(r[7] for r in drops),
                 previous_grid_ties=sum(r[7] for r in ties),
                 distinct_triples=len({tuple(r[:3]) for r in rows}),
                 minimum_two_step_rise=min(r[6] - r[4] for r in drops))
    return dict(counts=dict(stats), early_zeros=early, expanded=expanded,
                columns=['h', 'w', 'd', 'j', 'P[j-2]', 'P[j-1]', 'P[j]', 'previous_grid'],
                nonpositive=rows)


def low_drops(h, w, d):
    """Ordinary lower-half drops at heights 1 to 4, keyed by offset."""
    if h == 1 or d % 2 or h * w % 2:
        return {}
    b = d // 2
    if h == 2:
        return {u: 1 for u in range(b) if (w - b - u) % 2}
    if h == 3:
        return {0: 1} if (3 * w // 2 - b) % 6 in (1, 5) else {}

    def B(x):
        return ((x + 3)**2 + 6) // 12

    def C(i):
        return B(w - (i + 3 * (i % 2)) // 2) - B(w - i - 1)

    m = b - 1
    sizes = {u: C(m-u) - C(m+u+1) for u in range(m % 2, min(3, m) + 1, 2)}
    result = {u: s for u, s in sizes.items() if s > 0}
    require(bool(result) == (d != 4 or w % 2 == 0), h, w, d)
    return result


def test_products(rows):
    """Bounded checks by q-Pascal and direct coefficients. No proof relies on these."""
    high = {(h, w, d): {0: b - c} for h, w, d, j, a, b, c, old in rows if b > c}
    stats = Counter()
    factors = ((1,), (1, 1), (1, 2, 1), (1, 3, 3, 1), (2, 5, 9, 5, 2),
               (1, 2, 2, 3, 3, 2, 2, 1), (1, 2, 2, 4, 8, 4, 2, 2, 1))
    gaussian = [[1] for h in range(9)]
    for w in range(1, 41):
        for h in range(1, 9):
            g = [a + b for a, b in zip(gaussian[h] + [0] * h,
                                        [0] * w + gaussian[h-1])]
            gaussian[h] = g
            if w < h:
                continue
            for d in range(1, w + 2):
                p = [a + b for a, b in zip(g + [0] * d, [0] * d + g)]
                k = (h * w + d) // 2
                predicted = low_drops(h, w, d) if h < 5 else high.get((h, w, d), {})
                if h == 4 and d % 2 == 0:
                    a = [p[k-u] - p[k-u-1] for u in range(d // 2)]
                    require(all(x <= y for x, y in zip(a, a[2:])), w, d)
                    stats['height_four_two_steps'] += max(len(a) - 2, 0)
                for length in (*range(1, d + 2), len(p) + 1, len(p) + 2):
                    H = (len(p) + length - 2) // 2
                    actual = {}
                    for j in range(1, H + 1):
                        diff = coeff(p, j) - coeff(p, j - length)
                        if diff < 0:
                            actual[H-j] = -diff
                    target = predicted if length == 1 else {}
                    if length % 2 == 1 and d % 2 == 0:
                        r = length // 2
                        if h == 2:
                            target = {u-r: s for u, s in predicted.items() if u >= r}
                        elif h == 4 and r > 0:
                            target = {0: predicted[r]} if r in predicted else {}
                    require(actual == target, h, w, d, length, actual, target)
                    stats.update(interval_products=1, interval_steps=H)
                for Q in factors:
                    R = [0] * (len(p) + len(Q) - 1)
                    for i, x in enumerate(Q):
                        for j, y in enumerate(p):
                            R[i+j] += x * y
                    H = (len(R) - 1) // 2
                    losses = [(H-j, R[j-1] - R[j]) for j in range(H, 0, -1)
                              if R[j] < R[j-1]]
                    stats.update(multiplier_products=1, multiplier_steps=H)
                    require((not losses) == (R[H] >= R[H-1] >= coeff(R, H-2)), h, w, d, Q)
                    if losses:
                        z, sizes = zip(*losses)
                        require(h*w % 2 == d % 2 == 0 and len(Q) % 2 == 1,
                                h, w, d, Q)
                        require(z[0] <= 1 and z == tuple(range(z[0], z[-1]+1, 2))
                                and list(sizes) == sorted(sizes, reverse=True), h, w, d, Q)
                        require((h == 2 and z[-1] < d // 2) or (h == 4 and z[-1] <= 3)
                                or (h in (3, 5, 6, 7, 8) and z == (0,)), h, w, d, Q)
    return dict(stats)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true', help='compare with results.json')
    args = parser.parse_args()
    result = certify()
    result['bounded_tests'] = test_products(result['nonpositive'])
    if args.verify:
        expected = json.loads(Path(__file__).with_name('results.json').read_text(encoding='utf-8'))
        require(result == expected, 'results.json differs from the recomputation')
        print('Verified every field of results.json.')
        print(json.dumps(result['counts'], sort_keys=True))
    else:
        print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == '__main__':
    main()
