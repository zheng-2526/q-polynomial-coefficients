"""Bounds at K = 128 for the one-sided tails in Section 3."""

from functools import cache

from arithmetic import F, K, T, PI_LO, PI_HI, upper_root, exp_neg

# Lower and upper endpoints of a=n/N, total splits, lower p(1-p) at root.
# The last two rows use p=a and a separate log bound.
ROWS = (
    (F(0),     F(1, 6),   3, F(35, 144)),
    (F(1, 6),  F(1, 4),   3, F(15, 64)),
    (F(1, 4),  F(2, 5),   2, F(2, 9)),
    (F(2, 5),  F(1, 2),   1, F(6, 25)),
    (F(1, 2),  F(3, 4),   1, None),
    (F(3, 4),  F(31, 32), 1, None),
)

# Upper endpoint in units of pi, h_N bound, child or average h bound.
ARCS = (
    (4,    F(1, 4),  F(13, 20)),
    (16,   F(1, 6),  F(1, 3)),
    (None, F(1, 16), F(1, 8)),
)


def regular(j):
    """For j = 2 include 1/r in the integral. For j = 5 omit it."""
    assert j in (2, 5)
    total = 0
    for lo, hi, splits, pq in ROWS:
        n_min, n_max = K/(1-lo), K/(1-hi)
        area = min(F(1), (1+hi+hi**2)/3 + T)
        scale = upper_root(F(K, 12) * area)
        cost = area/(1-hi)**2 if j == 2 else F(1)
        if pq is None:
            prefactor = 3 * upper_root(K)
        else:
            prefactor = (F(3, 2)*upper_root(n_max))**splits
            if splits == 3:
                prefactor /= 2
        for endpoint, h, child in ARCS:
            if pq is None:
                extra = F(1, 8) if lo == F(1, 2) else F(0)
                exponent = K*(lo*(1-h) + extra*(1-h)**2)
                assert exponent > 20
                decay = exp_neg(exponent)
            else:
                x = 2*pq*(1-h)
                assert 0 < x < 1 and x*(n_min//2) > 20
                decay = (1-x)**(n_min//2)
                if splits > 1:
                    power = n_min//(2 if splits == 3 else 4)
                    decay *= (1-F(4, 9)*(1-child))**power
            y_max = scale * (endpoint or n_max) * PI_HI
            term = cost * prefactor * decay * y_max**(j+1)/(j+1)
            assert isinstance(term, F) and term > 0
            total += term
    return total


@cache
def gaussian_tail(j):
    """Integral of y^j exp(-y^2/2) from sqrt(4K/5) to infinity, upper bound."""
    square = F(4*K, 5)
    endpoint = upper_root(square)
    mass = exp_neg(square/2)
    if j == 0:
        return mass * endpoint / square
    if j == 1:
        return mass
    return endpoint**(j-1)*mass + (j-1)*gaussian_tail(j-2)


def bounds():
    h = upper_root(K)
    a = F(31, 32)
    q = 1-a
    # Continuous kernel over both frequency regions.
    def continuous(j):
        return gaussian_tail(j) + (PI_HI*h)**(j+1)*PI_LO**(-K)/(K-j-1)

    # Last arc and middle arc of the large-class case.
    def last(j):
        return (F(9, 4)*upper_root(q))**K * (PI_HI*K*h/q)**(j+1)

    ratio = F(33, 10)/(2*PI_LO)
    assert max(1/PI_LO, ratio, F(9, 4)*upper_root(q), 3*q/PI_LO) < F(4, 5)
    assert K*(F(2, 5)*a*a - F(1, 256)) > 20 and F(K, 5) > 20
    assert F(2*K, 5) > 31
    regular_diff = regular(2) + 1024*(gaussian_tail(2)+continuous(2))
    exponent = a*a*(K-2)*F(2, 5) - F(K, 256)
    large_diff = (
        2*K**2*(2*PI_HI)**2*exp_neg(exponent)*(2*h)**3/3
        + 5*K**2*h**3*(2*PI_HI)**5*ratio**(K-2)/(K-7)
        + last(2)/q**2
        + (PI_HI*h/q)**3*(3*q/PI_LO)**K/((K-3)*q**2)
    )
    fifth = gaussian_tail(5) + max(
        regular(5), ratio**K*(2*PI_HI*h)**6/(K-6) + last(5)
    )
    return regular_diff, large_diff, fifth, continuous(5)
