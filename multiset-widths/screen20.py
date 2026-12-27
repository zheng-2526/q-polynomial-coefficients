"""Exact certificate for the K = 20 shortcut failure. No input files required."""
from fractions import Fraction as Q
from math import comb, gcd, isqrt, lcm


def check(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


def instance():
    # F(x) has the sign of h_20''((20+x)/2) for 2 < x < 4.
    def value(x, unit, power):
        return sum((-1)**j * comb(20, j) * (x + (20-2*j)*unit)**power
                   for j in range(12))

    # Newton steps merely propose an enclosure. Check its endpoints directly.
    x, unit = 13, 5
    for j in range(2, 17):
        b = min(55000, 2**j + 4)
        g = 17 * value(x, unit, 16)
        x, unit = ((x*g - value(x, unit, 17)) << b) // (unit*g), 1 << b
    lo, hi = x-1, x+2
    check(2*unit < lo < hi < 4*unit)
    check(value(lo, unit, 17) < 0 < value(hi, unit, 17))

    # The whole root interval lies in the same continued-fraction cylinder.
    u, v = lo, unit
    p, prev_p, q, prev_q = 1, 0, 0, 1
    for _ in range(15815):
        t, r = divmod(u, v)
        u, v = v, r
        p, prev_p = t*p+prev_p, p
        q, prev_q = t*q+prev_q, q
    check(q > 0 and prev_q > 0 and prev_p*q - p*prev_q == 1)
    check(p*unit < lo*q and hi*(q+prev_q) < (p+prev_p)*unit)
    d, n = (11*p-88*prev_p)//2, (11*q-88*prev_q-21)//2
    check(2*d == 11*p-88*prev_p and 2*n+21 == 11*q-88*prev_q)
    check(10**8206 <= n < 10**8207 and d > 0 and d % 2 == 1)

    # Bound sigma*(d-Y) = d*sigma - R*P2/sqrt(240) - P2*beta/6.
    v2, v4, v6 = [sum((n+i)**j-i**j for i in range(1, 21)) for j in (2, 4, 6)]
    a, b = -Q(6*v4, 5*v2**2), Q(48*v6, 7*v2**3)
    beta = -a/3-a*a/3+11*b/120-Q(2, 5*20)-Q(26, 175*20**2)
    s = 1 << 128
    A = isqrt(d*d*v2*s*s//12)
    B = isqrt(v2*v2*s*s//240)
    low = Q(A*unit-(B+1)*hi, unit*s)-v2*beta/6
    high = Q((A+1)*unit-B*lo, unit*s)-v2*beta/6
    g = 449974394898487011
    check(v2 > 12 and 0 < g <= low*10**18 <= high*10**18 <= g+1 < 45*10**16)
    return n, d


def order(s):
    return 19 if s == 1 else 20//s


def waves():
    """Solve for the first 209 coefficients of 1/V and recheck all of them."""
    size = sum(range(2, 21))
    seq = [1]+[0]*(size-1)
    for j in range(2, 21):
        for m in range(j, size):
            seq[m] += seq[m-j]
    # The generating function of m^k on one residue class modulo s is
    # proper with denominator dividing V. Thus these 209 checks suffice.
    keys = [(s, a, k) for s in range(1, 21)
            for a in range(sum(gcd(s, i) == 1 for i in range(1, s+1)))
            for k in range(order(s))]
    check(len(keys) == size)
    rows = [[m**k if m % s == a else 0 for s, a, k in keys] for m in range(size)]
    # Integer forward elimination, then rational back substitution.
    mat = [r+[v] for r, v in zip(rows, seq)]
    for j in range(size):
        i = next(i for i in range(j, size) if mat[i][j])
        mat[j], mat[i] = mat[i], mat[j]
        for i in range(j+1, size):
            if mat[i][j]:
                row = [mat[j][j]*u-mat[i][j]*v for u, v in zip(mat[i], mat[j])]
                c = gcd(*row)
                mat[i] = [u//c for u in row]
    x = [Q(0)]*size
    for j in reversed(range(size)):
        x[j] = (mat[j][-1]-sum(c*y for c, y in zip(mat[j][:-1], x)))/mat[j][j]
    L = lcm(*(a.denominator for a in x))
    nums = [int(L*a) for a in x]
    check(all(sum(c*y for c, y in zip(r, nums)) == L*v for r, v in zip(rows, seq)))
    return L, dict(zip(keys, nums))


def difference(n, d):
    L, coeff = waves()
    # U[r][i] counts r-subsets of {1,...,20} with sum i.
    U = [[0]*211 for _ in range(21)]
    U[0][0] = 1
    for j in range(1, 21):
        for r in range(j, 0, -1):
            for i in range(j, 211):
                U[r][i] += U[r-1][i-j]
    J = (20*n+d)//2
    total = 0
    for r, row in enumerate(U):
        for m in (J-r*n, J-d-r*n):
            if m < 0:
                continue
            # Expand the small polynomials (m-i)^k before evaluating at m.
            z = [0]*19
            for i, u in enumerate(row):
                if u and m >= i:
                    for s in range(1, 21):
                        a = (m-i) % s
                        for k in range(19 if s == 1 else 20//s):
                            t = u*coeff.get((s, a, k), 0)
                            for b in range(k+1):
                                z[b] += t*comb(k, b)*(-i)**(k-b)
            v = 0
            for c in reversed(z):
                v = v*m+c
            total += (-1)**r*v
    delta, rem = divmod(total, L)
    check(rem == 0)
    return delta


if __name__ == "__main__":
    n, d = instance()
    print("K = 20, n has 8207 digits, d = floor(Y)+1, 20*n+d odd")
    print("449974394898487011 <= 10^18*sigma*(d-Y) <= 449974394898487012")
    delta = difference(n, d)
    check(delta < 0 and delta.bit_length() == 408844 and delta % 1000000007 == 718645296)
    print("delta < 0, 408844 bits, residue modulo 1000000007 = 718645296")
