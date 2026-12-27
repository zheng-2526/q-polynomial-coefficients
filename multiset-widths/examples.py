"""Independent finite width checks and an optional very long input test."""
import argparse
from contextlib import redirect_stdout
import difflib
from fractions import Fraction
from io import StringIO
from itertools import combinations
from math import comb
import json
from pathlib import Path
import subprocess
import sys
import certificate
import rounding as r


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def coefficients(sizes):
    """Gaussian Pascal recursion followed by convolution, with no division."""
    total, poly = sizes[0], [1]
    for size in sizes[1:]:
        rows = [[1] for _ in range(total+1)]
        for i in range(1, size+1):
            for j in range(1, total+1):
                rows[j].extend([0]*j)
                for t, value in enumerate(rows[j-1]):
                    rows[j][t+i] += value
        product = [0] * (len(poly) + size*total)
        for i, x in enumerate(poly):
            for j, y in enumerate(rows[-1]):
                product[i+j] += x*y
        total, poly = total + size, product
    require(poly == poly[::-1], "symmetry")
    require(all(poly[i-1] <= poly[i] for i in range(1, (len(poly)+1)//2)), "shape")
    return poly


def paired(a, d, offset=0):
    j = (len(a)-1 + d)//2 + offset

    def c(i):
        return a[i] if 0 <= i < len(a) else 0

    return c(j) - c(j-1) + c(j-d) - c(j-d-1)


def certify(a, d, strict=True):
    """Check every column comparison via running minima on the doubled lattice."""
    D = len(a)-1
    start = 1 if D % 2 == 0 else 2
    f = {}
    for x in range(start, 2*d+1, 2):
        j = (D+1+x)//2
        require(j <= D and a[j-1] > a[j], "positive band")
        f[x] = a[j-1] - a[j]
    ratios = {}
    for x in range(start, 2*d-2, 2):
        q = Fraction(f[x+2], f[x])
        ratios[x] = min(q, ratios.get(x-2, q))
    for x, q in ratios.items():
        prod = q * ratios[2*d-2-x]
        require(prod > 1 if strict else prod >= 1, "column comparison")


def finite(sizes, tie):
    ans = r.solve(sizes, audit=True)
    d, z = ans["candidate"], ans["delta"]
    args = r.data(sizes)
    k, p, beta = args[1:4]
    require(r.compare(k, p, beta, d-1) <= 0 < r.compare(k, p, beta, d), "floor")
    a = coefficients(sizes)
    require(z == paired(a, d) == r.difference(args, d, True), "three computations")
    require((z == 0) == tie, "tie")
    if tie:
        require(ans["position"] == "at or below lower", "small-K shortcut")
        require(ans["screen_agrees_with_delta"] is False and
                ans["conditional_max_W"] is ans["conditional_max_S"] is None,
                "warn on a conflicting shortcut")
    else:
        require(ans["position"] == "inside", "open screening interval")
    strict, weak = d - int(z <= 0), d - int(z < 0)
    certify(a, strict)
    if tie:
        certify(a, weak, strict=False)
    require(paired(a, weak+1) < 0 and paired(a, weak+2) < 0, "both failure parities")
    print(sizes, "d =", d, "J =", ans["J"], "eta =", ans["eta"], "delta =", z,
          "certified W,S =", weak, strict)


def long_input():
    # Check a 5001-digit size and compare the complete remote coefficient with
    # independent inclusion-exclusion. Only this small check uses 2^k subsets.
    text, k = "1"+"0"*5000, 9
    n = r.parse_size(text)
    require(n == 10**5000 == r.parse_size(hex(n)) == r.parse_size(bin(n)), "parser")
    sizes = [n] + [1]*k
    # Exercise the complete console interface, including its integer encoding.
    run = subprocess.run([sys.executable, "-B", r.__file__, "--stdin", "--audit"],
                         input=text + " 1"*k, capture_output=True, text=True, check=True)
    decoded = json.loads(run.stdout)
    d = int(decoded["candidate"], 16)
    require(int(decoded["sizes"][0], 16) == n and int(decoded["N"], 16) == n+k and
            int(decoded["floor_Y"], 16) == d-1, "encoding")
    _, _, p, beta, _, _ = r.data(sizes)
    require(r.compare(k, p, beta, d-1) <= 0 < r.compare(k, p, beta, d), "long floor")
    middle = (n*k + comb(k, 2) + d)//2
    z = 0
    for j in range(k+1):
        for subset in combinations(range(1, k+1), j):
            b = middle - j*n - sum(subset)
            for m in (b, b-d):
                if m >= 0:
                    z += (-1)**j * comb(m+k-2, k-2)
    require(z == int(decoded["delta"], 16), "long delta")
    print("10^5000 with nine singletons. h bits =", (d-1).bit_length(),
          "delta bits =", abs(z).bit_length(), "sign =", r.sign(z))
    print("Residues modulo 1000000007:", (d-1) % 1000000007, z % 1000000007)


def finite_checks():
    require(r.floor_y(4, 9, Fraction(0)) == 2, "synthetic integer")
    for alpha in map(Fraction, ("0", "1/5", "1/4", "9/20", "1/2")):
        # The radicals sqrt(12) and sqrt(27) are dependent. For these
        # synthetic parameters Y + alpha/sigma is exactly 2.
        beta = -6*alpha/9
        signs = [r.compare(4, 9, beta, d, alpha) for d in (1, 2, 3)]
        require(signs == [-1, 0, 1], "exact threshold equality")
    require(r.compare(4, 4, 0, 0) < 0 < r.compare(4, 4, 0, 4), "support")
    print("Synthetic comparisons: 5 exact equalities, 2 support checks")
    for profile in [(15, 12, 2), (15, 12, 1, 1), (36, 14, 3), (81, 15, 5, 2)]:
        finite(profile, False)
    for profile in [(17, 5, 2), (17, 5, 1, 1)]:
        finite(profile, True)
    poly = coefficients((22, 18))
    result = r.solve((22, 18), audit=True)
    require((result["candidate"], result["J"], result["delta"]) == (76, 236, 2372),
            "counterexample")
    require(result["screen_agrees_with_delta"] is False, "small-K discrepancy")
    require((paired(poly, 76), paired(poly, 76, -3)) == (2372, -5174), "earlier drop")
    print("(22, 18) d = 76 J = 236 differences at J-3,J = -5174 2372")
    for sizes, side in [((200, 1, 1, 1, 1, 1), "at or above upper"),
                        ((17, 5, 2), "at or below lower")]:
        ans = r.solve(sizes)
        require(ans["delta"] is None and ans["position"] == side, "screen skipped")
    require(r.solve((200, 1, 1, 1, 1, 1), True)["screen_agrees_with_delta"] is True,
            "agreement outside window")
    print("Screen: both skip branches and both audit outcomes checked")


def transcript():
    out = StringIO()
    with redirect_stdout(out):
        certificate.main()
        finite_checks()
        long_input()
    return out.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--long", action="store_true", help="include 5001-digit example")
    mode.add_argument("--verify", action="store_true",
                      help="run all checks and compare with expected.txt")
    options = parser.parse_args()
    if options.verify:
        expected = Path(__file__).with_name("expected.txt").read_text(encoding="utf8")
        actual = transcript()
        if actual != expected:
            diff = difflib.unified_diff(expected.splitlines(True), actual.splitlines(True),
                                        fromfile="expected.txt", tofile="actual")
            sys.exit("".join(diff))
        print(actual, end="")
        print("All checks matched expected.txt.")
    else:
        finite_checks()
        if options.long:
            long_input()
