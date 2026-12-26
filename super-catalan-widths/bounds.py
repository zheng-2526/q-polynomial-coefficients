"""Exact arithmetic for the numerical inequalities in the analytic proof.

All inputs are integers, Fractions, or terminating decimals parsed as Fractions.
This script checks numerical bounds at the endpoints used in the proof.
The integral inequalities and reductions to endpoints are proved on paper.
"""

from fractions import Fraction as F
from math import comb, factorial, prod


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def exp_bracket(x):
    """For 0 <= x <= 7, enclose exp(x) by 21 terms and a geometric tail."""
    x = F(x)
    check(0 <= x <= 7, ("exponent", x))
    lo = sum(x**k / factorial(k) for k in range(21))
    return lo, lo + (x**21/factorial(21))/(1-x/22)


def elementary():
    for x, y in [("7", "720"), (".694", "2"), ("2.31", "10"),
                 (".6", "20/11"), ("3", "20"), ("1.2", "3"),
                 ("2.1", "8"), (".6", "9/5"), ("1.5", "4"), ("1.805", "5")]:
        check(exp_bracket(F(x))[0] > F(y), ("exp lower", x, y))
    for x, y in [("1.09", "3"), ("1", "68/25")]:
        check(exp_bracket(F(x))[1] < F(y), ("exp upper", x, y))
    check(F("1.09")-F(7, 180) > F("1.05"), "mass")
    check(F(7, 3)+F(3, 360)+F(1, 6*180**2) < F(12, 5), "squares")
    r = 98-162*F(49, 100)
    check(r > 0 and r*r > 343, "minimum variance")
    check((2+F(1, 180))**5 / 5 < 7, "fourth powers")
    check(7/(2880*F(49, 400)**2) < F(1, 6), "quartic coefficient")
    check(1/(F("3.14")**2 * F(49, 400)) < F(5, 6), "rho")
    check(F(25, 36)/(1-F(5, 18)) < 1, "order eight")
    check(270**3*F(49, 400) > 1500**2 and 270**3 < 5*2000**2, "scale")


def arcs():
    a = F(".694") + F(1, 6) + F(5, 360)*F("3.31")
    b = F(".694") + F(1, 12) + (F(1, 40)+F(1, 360))*F("3.31")
    mid = F("1.05") - F(".012") - max(a, b)
    check(mid > F(".13"), "middle arc")
    r = F(11, 20)
    check((1+r)**2 < 3 and F(5, 4)*r*r/(1-r*r) < F(11, 20), "Lambert kernel")
    check(F(71, 200)**2 > F(1, 8), "sine")
    check(sum(F(1, i*((i+1)//2)) for i in range(1, 21)) < F(53, 25), "rearrangement")
    check(3+F(5, 4)*r**42 < F("3.01"), "long tail")
    rates = []
    for k in range(2, 21):
        short = F(71, 36000)*(F("3.91")*k+60)
        tail = F(301, 60)*(F(1, 20) - F(1, k*k*(20//k+1)))
        upper = F(".137") if k == 2 else F(".2446")
        check(tail < upper, ("tail", k))
        rates.append(F(21, 20)*(1-F(1, k))-min(F(9*k, 250), F(3, 10))-short-upper)
    check([rates[k-2] for k in [2, 3, 8, 9, 20]] == [
        F(328039, 1800000), F(82373, 400000), F(185513, 900000),
        F(80399, 400000), F(32461, 180000)], "outer arc breakpoints")
    check(min(rates) > F(".18"), "outer arc")
    print("Decay rates exceed 13/100 and 9/50. Lower bounds:", mid, min(rates))


def moment(n):
    """Integral of x^n against the normalized half-Gaussian for n even."""
    return prod(range(1, n, 2))


def norms():
    pi, I = F(22, 7), F(6, 5)   # upper and lower bounds respectively
    m, h = 180, F(1, 6*180)
    check(F(moment(10), 2)*h + F(3*moment(8), 2*m) == F(21, 16), "first norm")
    check(F(3, 2)*(2+8*15*h) < 4, "first Gaussian tail")
    check(F(4, 20**5)*20*m < F(1, 100), "first tail rate")
    check((pi/20)**3/3 < F(1, 750) and pi**3/3 < 11, "angular integrals")
    check(m**9 < (15*10**9)**2 and 1/(125*I**2) < F(3, 40)**2, "cubic scale")
    tail = 20*m*F(3, 40)*(15*10**9)*(F(1, 750*9*20**7)+F(11, 9*20**10))
    check(tail == F(975, 1024) and F(21, 16)+F(1, 100)+1 < F(5, 2), "remaining arcs")

    m, h = 270, F(1, 6*270)
    k = F(5, 6*m)*h
    fourth = F(moment(12), 2)*h + F(3*moment(10), 2*m)
    second = (F(moment(14), 6)*h**3 + moment(12)*h*k +
              F(moment(14), 2)*k*k + moment(10)*h/m**2)*m*m
    check(fourth < 9 and second < F("1.9"), "moments at 270")

    def wide(n):
        return F(3, 2)*2**(n//2)*moment(n)

    check(wide(4)+wide(8)*h < 20, "fourth Gaussian tail")
    check(wide(2)+wide(6)*h+wide(8)*k+wide(10)*h*h/2 < 4, "second Gaussian tail")

    def remaining(j):
        low = (pi/20)**(j+1)/(20**11*8)
        high = pi**(j+1)/(20**16*F(9, 5))
        return 2000**(j+1)*(low+high)/((j+1)*I)

    check(20*m*(remaining(4)+F(20, 20**7*4)) < F("9.18"), "fourth tail")
    check(m*m*(remaining(2)+F(4, 20**7*4)) < F(".00045"), "second tail")
    check((h/2+F(3, 2*m))/(2*I) < F(1, 2), "zeroth derivative")
    print("Moment and tail estimates hold at m=180 and m=270.")


def derivative(p):
    return [i*x for i, x in enumerate(p) if i > 0]


def norm_at_one(p):
    return sum(abs(sum(comb(i, j)*p[i] for i in range(j, len(p)))) * F(1, 100)**j
               for j in range(len(p)))


def localization():
    m, h = 270, F(1, 1600)
    p = [[1, 0, -1]]
    for _ in range(8):
        q = p[-1]
        p.append([u-v for u, v in zip(derivative(q)+[0, 0], [0]+q)])
    check(p[4] == [15, 0, -45, 0, 15, 0, -1], "P4")
    check([sum(p[4]), sum(derivative(p[4])), sum(p[6]), sum(p[8])]
          == [-16, -36, 132, -1216], "values at one")
    for j, order, lim in [(4, 1, 40), (4, 2, 65), (6, 1, 200), (8, 1, 500)]:
        q = p[j]
        for _ in range(order):
            q = derivative(q)
        check(norm_at_one(q) < lim, ("derivative", j, order))
    k = F(5, 6*m)*h
    check(-2*F(".99")+40*h+200*k+250*h*h < -F(39, 20), "crossing slope")
    check(F(4080, 216*m)+F(1600*5, 216*m) < 1, "crossing remainder")
    check(max(F(384, 36), F(110**2, 1536))+1 < 12, "offset")
    check(2+F(800, 147*m) < F("2.1"), "averaging")
    check(F(39**2*5*m, 80**2) > 17**2, "half-step margin")
    check(2*(1+8*h)+F(1, 3000) < F("2.02"), "N")
    check(exp_bracket(F("1.01")**2/2)[1] < F(5, 3), "central exponential")
    check((1-F(".991")**2-15*h)*F(3, 5) > 5*h/2, "left of crossing")
    check(exp_bracket(F("1.501")**2/2)[1] < 4, "right exponential")
    check(((1-18*h)*F(".018")-16*h)/4 > 5*h/2, "right of crossing")
    print("Hermite derivatives, localization and half-step margin verified.")


def ratios():
    h, z = F(1, 1000), F("2.02")
    check(exp_bracket(z*z/2)[1] < 8 and (1-15*h)/8-5*h/2 > F(1, 9), "G positive")
    check(9*5*h*z*z/2 < F(1, 10), "rough log derivative")
    check(4*F(4, 9)*4*F(3, 5) > F(5, 2)*(2-F(4, 9)), "central left")
    check(4*F(29, 9)/3 > F(5, 2) and exp_bracket(F(8, 9))[1] < 3, "central right")
    h = F(1, 1600)
    check(50 < 8**2, "third moment")
    left, right = F(3, 5), F(7, 5)
    V, v = F("2.1"), F("1.1")
    for x in (left, right):
        check(exp_bracket(x*x/2)[1]/x < V and abs(x-1/x) < v, "inverse Gaussian")
    check(1+1/left**2 < 4 and 2/left**3 < 10, "inverse Gaussian derivative")
    check(V*v < F("2.5") and V*(v*v+4) < 11 and V*(v**3+12*v+10) < 52, "V")
    a, b = F("3.5"), F("2.5")
    check(15+V*a < 23 and 30+b*a+V*b < 45, "F,F'")
    check(20+11*a+2*b*b+8*V < 90, "F''")
    check(34+52*a+33*b+24*b+20*V < 410, "F'''")
    u = h/F(".98")
    check(1-23*h > F(".98") and 90*u+(45*u)**2 < F(".06"), "log second")
    check(410*u+3*90*45*u*u+2*(45*u)**3 < F(".3") < 2/right**3, "log third")
    check(max(F(".61")*F("1.41"), F("1.39")*F(".63")) < F(".9"), "unbalanced")
    check(F(".999")*F(3, 5)*(1-15*h)-3*h > F(1, 2), "far shift, first term")
    check(F("1.9")*(1+10*h)/5+3*h < F(1, 2), "far shift, second term")
    print("Strict variance endpoint, logarithmic derivatives and far shifts verified.")


if __name__ == "__main__":
    elementary()
    arcs()
    norms()
    localization()
    ratios()
