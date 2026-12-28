"""Run all finite certificates with Python 3.10+ and assertions enabled."""

if not __debug__:
    raise RuntimeError("Assertions are required. Run python -B verify.py without -O.")

import sys

from arithmetic import F, K, L, T, elementary
from tails import bounds
from central import Majorants, log_coefficient, quotient_derivatives
from shift import high, location, middle, spline_bound
from shape import MARGIN, tests
from examples import boundary, obstructions
from screen import obstruction


def check(label, x, cap):
    """Compare exactly, then print a strict upper bound rounded towards +infinity."""
    assert isinstance(x, (int, F)) and isinstance(cap, (int, F))
    assert 0 <= x < cap, label
    scale = 10**14
    rounded = (x*scale)//1 + 1
    assert x < F(rounded, scale) < cap, label
    units, digits = divmod(rounded, scale)
    print(f"{label} < {units}.{digits:014d} < {cap}")


def verify():
    assert K == 128 and L == 12 and T == F(1, K)
    elementary()
    first, last, fifth, cont = bounds()
    check("Regular tail difference / (r tau^3)", first*K**3, F(".000129"))
    check("Large-class tail difference / (r tau^3)", last*K**3, F(".000050"))
    check("Discrete fifth tail", fifth, F(11, 10**7))
    check("Spline fifth tail / tau^5", cont*K**5, F(1, 10**6))

    assert log_coefficient(1) == F(1, 2)
    p, u = Majorants(), Majorants(continuous=True)
    central = p.total(2, True)*K**3
    check("Central difference and polynomial tail / (r tau^3)", central, F(".000857"))
    check("Full difference / (r tau^3)", central+max(first, last)*K**3, F(".000986"))
    for j, cap in ((2, F(".000096")), (3, F(".000639"))):
        check(f"Spline error {j} / tau^5", (u.total(j)+cont)*K**5, cap)
    uniform = F(12, 10**7)
    for j in range(6):
        check(f"Absolute error {j}", p.total(j)+max(cont, fifth), F(".000001019"))
    for j, cap in ((0, 3), (2, 12), (3, 31)):
        check(f"Gaussian comparison {j}", p.correction(j)+uniform, F(cap, 1000))
    for j, (x, cap) in enumerate(zip(quotient_derivatives(p), (12, 22, 27, 42))):
        check(f"Hermite quotient derivative {j}", x, F(cap, 1000))

    tests()
    check("Spline residual / tau^5", spline_bound(), F(".33"))
    ranges = []
    for b in (1, 2):
        for sign in (1, -1):
            label = f"b = {b}, " + ("lower" if sign > 0 else "upper")
            ranges.append(location(b, sign))
            cap = F(".00779") if b == 1 else F(".00791")
            check(label + ", orders 6..12", middle(b, sign), cap)
            check(label + ", orders > 12", high(b, sign)*K**3, F(".0000021"))
    for values, name, cap in zip(zip(*ranges),
                                 ("|Z_b - 1|", "|s_b| / (r tau)", "First derivative / (r tau)",
                                  "Spline second derivative"),
                                 (F(".007"), F(1), F(4), F(3))):
        check(name, max(values), cap)
    loss = F(".0081") + F(".000003") + 7*T**3 + 2*F(".00099") + 6*F(".001")*T**3
    check("Total loss / (r tau^3)", loss, F(".011"))
    assert MARGIN-loss > F(".008")
    print("All four endpoint margins exceed 0.008 r tau^3 after Gaussian rescaling.")
    boundary()
    obstructions()
    obstruction()
    print("All finite certificates passed.")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(newline="\n")
    verify()
