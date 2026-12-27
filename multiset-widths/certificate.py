"""Exact finite identities in the paper. Python 3.9+ and the standard library."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def coefficients(values):
    """Newton interpolation at 0,1,... for a polynomial in Z[x]."""
    vals = list(values)
    basis = [1]
    result = [0] * len(vals)
    for j in range(len(vals)):
        a, rem = divmod(vals[0], factorial(j))
        require(rem == 0, "nonintegral Newton coefficient")
        for i, b in enumerate(basis):
            result[i] += a * b
        # Replace the basis polynomial B by (x-j)B.
        basis = [u - j * v for u, v in zip([0] + basis, basis + [0])]
        vals = [b - a for a, b in zip(vals, vals[1:])]
    return result


def gaps(v, w, left, h):
    """Evaluate the two cleared polynomials at one grid point."""
    x, d, m = (v, 1 + v, v) if left else (1 + v, 1, 1)

    def moment(j, power):
        b = sum(comb(2*j+1, i) * x**i * d**(2*j-i) for i in range(2*j+1))
        return (1+w)**j * b - m**(2*j) * w**power * (1+w)**(j-power)

    a, b, c, e = [moment(j, power) for j, power in enumerate(h, 1)]
    f = 4500846*b**3 - 12453750*a*b*c + 8977500*a*a*e + 24500*a**6
    g = 875*d*d*(1+w)*a**5
    # Cross-check the cleared expression against the unscaled rational one.
    t, m0, s = Q(x, d), Q(m, d), Q(w, 1+w)
    A, B, C, E = [((1+t)**(2*j+1) - t**(2*j+1) - m0**(2*j)*s**power)/(2*j+1)
                  for j, power in enumerate(h, 1)]
    phi = Q(126, 125)*B**3/A**5 - Q(82, 35)*B*C/A**4
    phi += Q(228, 175)*E/A**3 + Q(4, 125)*A
    require(Q(f, 2625*g) == phi, "cleared expression")
    return f - 741*g, 1286*g - f


def check_table():
    for left, degree, rows in [
        (True, 12, [({(12, 6)}, 400721), (set(), 76154)]),
        (False, 10, [({(0, 6)}, 31255875), ({(9, 0), (10, 0)}, 14401800)]),
    ]:
        branch = "t <= 1" if left else "t >= 1"
        for h in [(1, 1, 3, 1), (1, 2, 1, 4)]:
            values = [[gaps(v, w, left, h) for w in range(7)] for v in range(13)]
            for k, (holes, smallest) in enumerate(rows):
                # Interpolate in w, then in v, using the full degree bounds.
                cols = [coefficients(cell[k] for cell in row) for row in values]
                array = [coefficients(col) for col in zip(*cols)]
                table = {(i, j): c for j, row in enumerate(array)
                         for i, c in enumerate(row) if c}
                target = set(product(range(degree+1), range(7))) - holes
                require(set(table) == target, "support")
                require(min(table.values()) == smallest, "minimum")
                print(branch, "h =", "".join(map(str, h)),
                      ["lower", "upper"][k], "positive =", len(table),
                      "minimum =", smallest)


def check_root():
    """Verify the Taylor residual through weight 3 by polynomial identity."""
    hermite = [1, 1]
    for i in range(1, 14):
        hermite.append(hermite[-1] - i * hermite[-2])
    # e^(1/2) g^(j)(1), g = -(exp(-x^2/2))''.
    g = [(-1)**(j+1) * hermite[j+2] for j in range(13)]

    def mul(p, q):
        return [sum(p[j] * q[i-j] for j in range(i+1)) for i in range(4)]

    def residual(a, b, c, gamma):
        shift = [0, -a/3, -a*a/3 + 11*b/120,
                 gamma - 7*a**3/12 + 41*a*b/144 - 19*c/1260]
        # (weight, derivative order, scalar) from the exponential series.
        terms = [(0, 0, 1), (1, 4, a/24), (2, 6, b/720),
                 (2, 8, a*a/1152), (3, 2, gamma), (3, 8, c/40320),
                 (3, 10, a*b/17280), (3, 12, a**3/82944)]
        value = [0] * 4
        for weight, order, scalar in terms:
            power = [0] * 4
            power[weight] = scalar
            for j in range(4 - weight):
                factor = Q(g[order+j], factorial(j))
                value = [p + factor*q for p, q in zip(value, power)]
                power = mul(power, shift)
        require(value == [0]*4, "root residual")
        return shift[1:]

    for sample in product(range(4), range(2), range(2), range(2)):
        residual(*map(Q, sample))
    continuous = residual(-Q(6, 5), Q(48, 7), -Q(432, 5), Q(0))
    require(continuous == [Q(2, 5), Q(26, 175), -Q(4, 125)], "continuous root")
    print("Root residual: zero through weight 3 on the 4 x 2 x 2 x 2 grid")
    print("Continuous coefficients:", *continuous)


def check_scales():
    # S(x) = sinc(sqrt(x)). Extract log S by using S' = S (log S)'.
    s = [Q((-1)**j, factorial(2*j+1)) for j in range(5)]
    ell, cumulants = [Q(0)], []
    for j in range(1, 5):
        ell.append(s[j] - sum((i*ell[i]*s[j-i] for i in range(1, j)), Q(0))/j)
        cumulants.append(ell[j]*(-1)**j*factorial(2*j)/4**j)
    require(cumulants == [Q(1, 12), -Q(1, 120), Q(1, 252), -Q(1, 240)], "cumulants")
    a, b, c = [k*12**j for j, k in enumerate(cumulants[1:], 2)]
    h = [-7*a**3/12, 41*a*b/144, -19*c/1260]
    require(h == [Q(126, 125), -Q(82, 35), Q(228, 175)], "cubic")
    require(sum(h) == -Q(4, 125), "cubic at one")
    print("Cumulant multipliers:", *cumulants)
    print("Cubic H coefficients:", *h)
    for odd, low, high in [(0, Q(187, 875), Q(3911, 15750)),
                           (1, Q(1623, 3500), Q(15697, 31500))]:
        eta = Q(1+odd, 2)
        base = (1+4*eta**2)/12
        require(low == base + Q(741, 2625)/6, "sharp lower limit")
        require(high == base + Q(1286, 2625)/6, "sharp upper limit")
        left, right = Q(1, 5) + Q(odd, 4), Q(1, 4) + Q(odd, 4)
        require((low-left, right-high) == (Q(12, 875), Q(53, 31500)), "margins")
        print("eta =", eta, "limiting extrema =", low, high,
              "screen margins =", low-left, right-high)


def main():
    check_scales()
    check_root()
    check_table()


if __name__ == "__main__":
    main()
