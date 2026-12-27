"""Two small-K examples. Standalone Python >=3.9. All decisions are exact."""
from fractions import Fraction as F
from math import comb, isqrt


def check(value):
    if not value:
        raise ArithmeticError('failed check')


def brackets(n,k,r0,h):
    P,U,V = [sum((n+i)**j-i**j for i in range(1,k+1)) for j in (2,4,6)]
    a,b = -F(6*U,5*P**2),F(48*V,7*P**3)
    beta = -a/3-a*a/3+11*b/120-F(2,5*k)-F(26,175*k*k)
    T = 10000  # R=sqrt(K/3) z_K^circ at the two endpoints r/T
    def sign(r):
        return sum((-1)**i*comb(k,i)*max((k-2*i)*T+r,0)**(k-3) for i in range(k+1))
    check(0<r0<r0+1<T*k and sign(r0)<0<sign(r0+1) and beta>0)
    s,w = [isqrt((T*T*P)//m) for m in (12,k)]
    lo,hi = [(F((w+i)*(r0+i),T)+2*beta*(s+i))/T for i in (0,1)]
    check(h<lo<hi<h+1 and (h+1-hi)*s/T>F(1,2))
    print((n,k),'D',n*k,'P2',P,'sigma^2',F(P,12),'beta',beta)
    print(r0,'< 10^4 R <',r0+1,'and',lo*T//1,'< 10^4 Y <',hi*T//1+1)


def example(n,k,r0,h,weak,strict):
    brackets(n,k,r0,h)
    D = n*k
    G = [[1] for _ in range(k+1)]
    for v in range(1,n+1):
        for u in range(1,k+1):
            G[u].extend([0]*u)
            for i,c in enumerate(G[u-1]):
                G[u][i+v] += c
    M = G[k]
    check(M==M[::-1] and sum(M)==comb(n+k,k))
    def diff(j):
        return M[j]-M[j-1]   # only strictly internal arguments are used
    def central(d):
        j = (D+d)//2
        return diff(j)+diff(j-d)
    check(all(diff(j)>=0 for j in range(1,D//2+1)))
    print('d, J_d, delta(d):',[(d,(D+d)//2,central(d)) for d in range(h-1,h+3)])
    check(central(h+1)<0 and central(h+2)<0)
    # All shifted columns below are in a verified positive/negative band.
    check(D%2==0 and all(diff(j)<0 for j in range(D//2+1,D//2+weak+1)))
    count = 0
    for j in range(D//2+1,D//2+weak):
        cols = [(diff(j-i),diff(j+1-i)) for i in range(weak+1)]
        for a,b in cols:
            if a<0:
                for u,v in cols:
                    if v>0:
                        check(b*u<a*v)
                        count += 1
    orbits = 0
    for d in range(strict+1):
        for j in range(D//2+1,(D+d)//2+1):
            for i in range(d//2+1):
                z = diff(j-i)+diff(j-d+i)
                check(z>=0 and (i>0 or z>0))
                orbits += 1
    print('strict adjacent minors',count,'reciprocal orbit checks',orbits)
    if k==22:
        check((central(h),central(h+1))==(-6291,-76723768))
        print('m434,...,m437',M[434:438])
    else:
        z = [136*diff(j)+135*diff(j-52) for j in (143,144)]
        check(central(52)==318 and z==[-16534,793])
        print('m90,...,m92 and m142,...,m144',M[90:93],M[142:145])
        print('136 + 135 q^52 at ranks 143 and 144:',z)
    print('certified maxima W,S',weak,strict)


if __name__=='__main__':
    example(34,22,27580,122,121,121)
    example(16,15,22971,52,51,52)
