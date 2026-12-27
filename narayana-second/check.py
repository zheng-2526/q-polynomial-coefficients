"""Recompute finite certificates for the second constants. Python 3.9+, no dependencies."""
import json
import sys
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

# Closed intervals with outward rounding. Integers below are in units of 1/S.
S = 10**80


class I:
    def __init__(self, a, b=None):
        self.lo, self.hi = a, a if b is None else b
        assert self.lo <= self.hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        z = box(other)
        return I(self.lo + z.lo, self.hi + z.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) - self

    def __mul__(self, other):
        z = box(other)
        ends = [a*b for a in (self.lo, self.hi) for b in (z.lo, z.hi)]
        return I(min(ends)//S, -(-max(ends)//S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        z = box(other)
        assert z.lo * z.hi > 0
        return self * I(S*S//z.hi, -(-S*S//z.lo))

    def __rtruediv__(self, other):
        return box(other) / self

    def __pow__(self, n):
        if n < 0:
            return 1 / (self**(-n))
        if n == 0:
            return box(1)
        t = self**(n//2)
        return t*t if n % 2 == 0 else t*t*self

    def __lt__(self, other):
        return self.hi < box(other).lo

    def __gt__(self, other):
        return box(other) < self


def box(value):
    if isinstance(value, I):
        return value
    a = F(value) * S
    return I(a//1, -(-a//1))


def bounds(z, digits=16):
    assert 1 <= digits <= 80

    def display(i):
        whole, part = divmod(abs(i), 10**digits)
        return ("-" if i < 0 else "") + f"{whole}.{part:0{digits}d}"
    step = S//10**digits
    return [display(z.lo//step), display(-(-z.hi//step))]


def exp_pos(z, n=48):
    assert 0 < z < 4
    total = term = box(1)
    for k in range(1, n+1):
        term = term*z/k
        total += term
    rem = term*z/(n+1)/(1-z/(n+2))
    return I(total.lo, total.hi + rem.hi)


def log_pos(z):
    t = (z-1)/(z+1)
    assert 0 < t < F(1, 3)
    total = 2*sum(t**n/n for n in range(1, 111, 2))
    return I(total.lo, total.hi + (2*t**111/(111*(1-t*t))).hi)


def root_interval(left, right, degree):
    # A Taylor lower bound suffices on the left. Use the full tail on the right.
    left, right = box(left), box(right)
    assert exp_pos(left, degree) > (4+3*left)/(4-left)
    assert exp_pos(right, degree) < (4+3*right)/(4-right)
    return I(left.lo, right.hi)


def constants(z):
    c = 3*(3-8/z)/28
    kappa = (14-3*z)*(4-z)/(3*(3*z-8)**2)
    assert F(2, 39) < kappa < F(2, 33)
    # Differentiate W before substituting 1/(exp(z)-1) = 1/z - 1/4.
    q = 1/z - F(1, 4)
    w = 1/z**2 - q*(1+q)
    v = q*(1+q)
    w1 = -2/z**3 + v*(1+2*q)
    w2 = 6/z**4 - v*(1+6*v)
    w3 = -24/z**5 + v*(1+2*q)*(1+12*v)
    p1 = (13*z+17*(2*z*w+z*z*w1))/2
    p2 = (13+17*(2*w+4*z*w1+z*z*w2))/2
    p3 = 17*(6*w1+6*z*w2+z*z*w3)/2
    s1 = 11/(8*w)
    s2 = -(p1+2*w1*s1**2)/(4*w)
    s3 = -(4*w1*s1*s2+2*w2*s1**3/3+p2*s1)/(4*w)
    var = [4*w, 4*w1*s1, 4*w1*s2+2*w2*s1**2+p2,
           4*w1*s3+4*w2*s1*s2+2*w3*s1**3/3+p3*s1]
    g = gap_series()
    Y = [sum(g[i-j]*var[j] for j in range(i+1)) for i in range(4)]
    A, B1, C1 = Y[1:]
    # Check that the two independent evaluations are consistent.
    assert (Y[0]-c).lo <= 0 <= (Y[0]-c).hi
    diff = A-12*c*(11*kappa/2-F(1, 3))
    assert diff.lo <= 0 <= diff.hi
    B0, C0 = F(-1529, 98), F(-92207, 196)
    assert -box("0.022891") < A < -box("0.022890")
    assert -box("10.861") < B1 < -box("10.860")
    assert -145 < C1 < -box("144.99")
    u, d = F(1, 7), F(8, 75)
    assert F(1, 24) < c < F(1, 12) < d < F(3, 28) < u
    H = (A*A/c-A/u)/2
    plus = 1-(B1-A*B0)/H
    G = (C1-A*C0 + (plus-1)*(A*B1/c-A*B0/u)
         + (plus-1)*(plus-2)*(A**3/c**2-A/u**2)/6)
    assert box("0.08327") < H < box("0.08328")
    assert box("135.70") < plus < box("135.71") and 3272 < G < 3273
    assert c/u < box("0.581") and -A < box("0.023")
    assert F(23, 1000)*F(581, 1000)**134 < F(1, 10**33)
    return {"z": z, "c": c, "kappa": kappa, "A": A, "B1": B1, "C1": C1,
            "theta0": (u-d)/(u-c), "theta1": 1/(1-A),
            "critical_quadratic": (B1-A*B0)/(1-A), "p_plus": plus,
            "H": H, "G": G, "2G/H": 2*G/H, "3G/H": 3*G/H}


def certify_constants():
    # Recheck the short enclosures in the paper before refining for display.
    root_interval("3.59", "3.60", 10)
    constants(root_interval("3.59351196944742608", "3.59351196944742609", 36))
    cert = constants(root_interval("3.593511969447426082272169884555315798860946",
                                   "3.593511969447426082272169884555315798860947", 64))
    u, d = F(1, 7), F(8, 75)
    c, A = cert["c"], cert["A"]
    # At order p = -t this is -A / tau(p).
    def ratio(t):
        return -A*(u/c)*(exp_pos(t*log_pos(box(u/d)))-1)/(1-1/exp_pos(t*log_pos(d/c)))

    assert ratio(11) > box("1.004") and ratio(10) < box("0.754")
    low, high = map(box, ("10.9856134131335087", "10.9856134131335088"))
    assert ratio(low) < 1 < ratio(high)
    cert["p_minus"] = I(-high.hi, -low.lo)
    return c, {key: bounds(val) for key, val in cert.items()}


def p(n):
    if n < 0:
        return 0
    if n <= 2:
        return (1, 2, 5)[n]
    v = n-1
    w = 14*v**3 + (273+9*(-1)**n)*v + 8*(1-n % 3)
    assert w % 72 == 0
    return w//72


def gap_series():
    # Recover T^{-3} p_{b+i} by interpolation in 1/T on four multiples of six.
    def mul(a, b):
        return [sum(a[k]*b[j-k] for k in range(len(a)) if 0 <= j-k < len(b))
                for j in range(len(a)+len(b)-1)]

    def interp(i):
        xs = {b: F(2, 2*b+7) for b in (6, 12, 18, 24)}
        out = [0]*4
        for b, x in xs.items():
            a = [x**3*p(b+i)]
            for y in xs.values():
                if x != y:
                    a = mul(a, [-y/(x-y), 1/(x-y)])
            out = [s+t for s, t in zip(out, a)]
        return out

    l, m, r = (interp(i) for i in (-2, -1, 0))
    den = mul(m, m)
    num = [a-b for a, b in zip(den, mul(l, r))]
    assert num[:2] == [0, 0]
    g = []
    for i in range(4):
        g.append((num[i+2]-sum(g[k]*den[i-k] for k in range(i)))/den[0])
    assert g == [F(3, 7), 3, F(-11169, 196), F(-145293, 98)]
    assert [g[i]/3+F(95, 12)*g[i-2] for i in (2, 3)] == [F(-1529, 98), F(-92207, 196)]
    return g


def multiply(a, k):
    return [v-(a[n-k] if n >= k else 0) for n, v in enumerate(a)]


def direct(m, a, b):
    # Evaluate the factorial ratio by multiplying then dividing formal series.
    top = [2*m, m+a+b, a+b]
    bottom = [m, a, b, m+a, m+b]
    f = [1]+[0]*(m*m+2*a*b)
    for k in range(1, max(top)+1):
        e = sum(i >= k for i in top) - sum(i >= k for i in bottom)
        for _ in range(e):
            f = multiply(f, k)
        for _ in range(-e):
            for i in range(k, len(f)):
                f[i] += f[i-k]
    return f


def identities():
    a = list(map(p, range(11)))
    for k in (1, 2, 2, 3):
        a = multiply(a, k)
    assert a == [1]*4 + [2]*3 + [1]*4
    q = lambda k: sum(p(k-i) for i in (1, 2, 5, 6))
    assert [q(k+1)-2*q(k)+q(k-1) for k in range(5)] == [1, 1, 2, 3, 6]
    count = triples = 0
    for b in range(2, 81):
        f = direct(4, 2, b)
        a = list(map(p, range(len(f))))
        for k in (1, 2, 5, 6):
            a = multiply(a, b+k)
        assert a == f == f[::-1]
        count += len(f)
        if b >= 6:
            assert direct(3, 1, b)[b:b+3] == [5*b-10, 5*b-6, 5*b-2]
            triples += 1
    return {"four_factor_coefficients": count, "Catalan_triples": triples}


def sample(b, j):
    # Pair factors for (m,a)=(4,2). Locate the tilt by bisection in q.
    exps = [(k, 1) for k in (1, 1, 2, 2, 3, 4)]
    exps += [(k, -1) for k in (7, 8, b+1, b+2, b+5, b+6)]

    def moment(q, order):
        return sum(sign*k**order * (q**k)/(1-q**k)**order for k, sign in exps)

    lo, hi = 0, S  # increasing mean from zero to D/2
    for _ in range(180):
        mid = (lo+hi)//2
        value = moment(I(mid), 1)
        if value < j:
            lo = mid
        else:
            assert value > j
            hi = mid
    assert moment(I(lo), 1) < j < moment(I(hi), 1)
    assert j+1 <= b
    l, m, r = a = list(map(p, (j-1, j, j+1)))
    gap = 1-F(l*r, m*m)
    return a, box(gap*(12+F(b*(b+7), 3))), gap*moment(I(lo, hi), 2)


def finite(c):
    data = []
    for b, j in ((355, 353), (360, 359), (361, 359), (3600, 3599), (6000000, 5999999)):
        a, X, Y = sample(b, j)
        assert (Y > c) if b == 361 else (Y < c)
        if b == 355:
            assert a == direct(4, 2, b)[j-1:j+2] == [8409843, 8481831, 8554406]
        data.append({"b": b, "j": j, "three_coefficients": a,
                     "X": bounds(X, 19), "Y": bounds(Y, 19)})
    return data


def crossings(c):
    # Compare absolute slopes from the limit and between adjacent vectors.
    result = []
    for b in (42000, 132000, 12000000):
        points = [sample(k, k-1)[1:] for k in (b, b+6, b+12)]
        u = F(1, 7)
        for n in (135, 136):
            U = [u*((X/u)**n-1)/n for X, Y in points]
            Z = [c*(1-(Y/c)**n)/n for X, Y in points]
            rho = [z/v for z, v in zip(Z, U)]
            sec = [(Z[i]-Z[i+1])/(U[i]-U[i+1]) for i in range(2)]
            assert U[0] > U[1] > U[2] > 0 and Z[0] > Z[1] > Z[2] > 0
            if n == 136 or b == 42000:
                assert rho[0] < rho[1] < rho[2]
            else:
                assert rho[0] > rho[1] > rho[2]
            if n == 136 or b != 12000000:
                assert sec[0] < sec[1]
            else:
                assert sec[0] > sec[1]
            # The fourth vector is the limit (u,c). In these transformed
            # coordinates it is the origin. For a finite chain all slopes must
            # increase strictly for every vector to be uniquely selectable.
            if b == 132000:
                assert (sec[1] > rho[2]) if n == 135 else (sec[1] < rho[2])
                a, bnd, d, e = (1062, 1063, -689, -688) if n == 135 else (6796, 6797, 5612, 5613)
                assert a < 10**14*(sec[1]-sec[0]) < bnd
                assert d < 10**10*(rho[2]-sec[1]) < e
                slopes = [0, sec[0], sec[1]]
                if n == 136:
                    slopes.append(rho[2])
                slopes.append(1)
                tests = list(zip(U, Z))
                if n == 136:
                    tests.append((box(0), box(0)))
                for i, (lft, rgt) in enumerate(zip(slopes, slopes[1:])):
                    assert lft < rgt
                    lam = (lft+rgt)/2
                    values = [lam*x-y for x, y in tests]
                    assert all(values[i] < v for k, v in enumerate(values) if k != i)
            result.append({"b": b, "order": n,
                           "rho_next_minus_rho": bounds(rho[1]-rho[0], 24),
                           "secant_next_minus_secant": bounds(sec[1]-sec[0], 24),
                           "rho_last_minus_secant_next": bounds(rho[2]-sec[1], 24)})
    return result


def main():
    c, cert = certify_constants()
    results = {"intervals": cert, "identities": identities(), "examples": finite(c),
               "comparisons": crossings(c)}
    if sys.argv[1:] == ["--verify"]:
        assert results == json.loads(Path(__file__).with_name("results.json").read_text("utf-8"))
        print("All certificates match results.json.")
    elif not sys.argv[1:]:
        print(json.dumps(results, indent=2, sort_keys=True))
    else:
        raise SystemExit("Usage: python -I -B check.py [--verify]")


if __name__ == "__main__":
    main()
