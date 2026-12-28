# Coefficients of q-polynomials

The generating polynomial for partitions in an $m\times m$ square appears as $T_{m,0}$, $F_{m,0,0}$ and $G(m,m)$ in the first three papers below.

## Multiplier widths for q-super Catalan polynomials

[Paper (PDF)](super-catalan-widths/widths.pdf "Exact multiplier widths for unimodality of q-super Catalan polynomials") · [Examples and checks](super-catalan-widths/README.md)

A multiplier's width is the distance between its lowest and highest exponents. For integers $m\ge31$ and $0\le s\le m$, what is the largest width at which **every** nonzero multiplier with nonnegative real coefficients preserves unimodality of $T_{m,s}$?

For an explicit shift $N$, comparing the coefficient at the lower midpoint of $(1+q^N)T_{m,s}$ with its predecessor gives the exact cutoff. The same comparison gives the cutoff for unimodality with at most two maximizing indices.

For $(m,s)=(31,0)$ both cutoffs are 144. At width 145, $1+q^{145}$ breaks unimodality while $1+q+\cdots+q^{145}$ preserves it. To check the cutoffs from the repository root with Python 3.10 or later, run

```sh
cd super-catalan-widths
python -B widths.py 31 0 145
```

## Interior log-concavity for q-super Narayana polynomials

[Paper (PDF)](narayana-curvature/narayana.pdf "Sharp interior log-concavity for individual q-super Narayana polynomials") · [Definitions and checks](narayana-curvature/README.md)

Fix integers $m\ge0$ and $0\le a\le b$. Write $f_j$ for the coefficient of $q^j$ in a single polynomial $F_{m,a,b}$. Except when $(m,a)$ is $(0,2)$ or $(2,2)$, the coefficients are strictly log-concave at every index at least $K$ steps from both ends. The same $K$ works for all these polynomials.

More precisely, let $V$ be the variance of the exponent after exponential tilting to mean $j$. In this range,

```math
V\left(1-\frac{f_{j-1}f_{j+1}}{f_j^2}\right)>\frac{1}{24}.
```

The constant $1/24$ is sharp. Along nonexceptional sequences receding from both ends, the left side tends to $1/24$ exactly when eventually $(m,a)=(2,1)$ and $j$ is one step from the center. The same bound and characterization hold with the untilted variance $V_0$ in place of $V$.

A square example forces $K\ge36$ for this inequality. The proof gives no numerical upper bound on $K$.

## Unimodality of shifted Gaussian sums

[Paper (PDF)](shifted-gaussians/paper.pdf "Two central comparisons for unimodality of shifted Gaussian sums") · [Reading guide and checks](shifted-gaussians/README.md)

Let $G(h,w)$ count partitions by size in an $h\times w$ rectangle, with $1\le h\le w$. For an integer shift $1\le d\le w+1$, form $R=(1+q^d)G(h,w)Q$, where $Q$ is a nonzero reciprocal unimodal polynomial with nonnegative real coefficients.

Set $H=\lfloor\deg R/2\rfloor$ and extend the coefficients by zero. Then $R$ is unimodal exactly when $R_H\ge R_{H-1}\ge R_{H-2}$.

Both comparisons matter. For $(h,w,d)=(4,27,28)$ and $Q=1+(1+t)q+q^2$ with $t\ge0$, they give the lower and upper bounds in $1/2\le t\le4$, respectively.

## Second sharp constants for q-super Narayana polynomials

[Paper (PDF)](narayana-second/second.pdf "Second sharp constants for the Turán gap of individual q-super Narayana polynomials") · [Definitions and checks](narayana-second/README.md)

Exclude $(m,a)=(0,2),(2,2)$ and, for $(m,a)=(2,1)$, the two positions one step from the center. As the minimum distance $K$ from both ends grows, the infimum of the relative Turán gap times the variance tends to $8/75$ with the original variance and to $c=0.082903456\ldots$ with the variance after tilting to mean $j$.

For all sufficiently large $K$, the tilted product falls below $c$ exactly when $(m,a)=(4,2)$, $6\mid b$ and the nearer end is $b-1$ steps away. The minimum occurs at the two reflected positions for $b=6\lceil(K+1)/6\rceil$.

## [Sparse critical ties for q-super Catalan polynomials](critical-ties/)

[Paper](critical-ties/ties.pdf) · [TeX](critical-ties/ties.tex) · [Exact examples](critical-ties/check.py)

The two [multiplier width bounds](super-catalan-widths/) differ exactly when the lower middle coefficient of $(1+q^N)T_{m,s}$ equals its predecessor at a prescribed shift $N$. For every $\varepsilon>0$, there are $O_\varepsilon(m^\varepsilon)$ such ties per row and $O_\varepsilon(X^{1/2+\varepsilon})$ in total for $31\le m\le X$, $0\le s\le m$. For fixed $K>0$ and sufficiently large $m$, the same equality at any shift $0\le d\le K m^{3/2}\sqrt{\log m}$ forces $d=N$. Whether a critical tie ever occurs remains open.

## [Critical multiplier widths for multiset inversions](multiset-widths/)

[Paper](multiset-widths/rounding.pdf) · [TeX](multiset-widths/rounding.tex) · [Exact evaluator](multiset-widths/rounding.py) · [Finite checks](multiset-widths/examples.py) · [Small counterexamples](multiset-widths/short_examples.py) · [Sign screen at K = 20](multiset-widths/screen20.py)

Let $K$ count the letters outside a largest class in a multiset of size $N$. Comparing the discrete and continuous root remainders for both parities gives sharp error bounds and stability at both extremes for the specified reference $Y$, uniformly with no bound on $N/K$. For all sufficiently large $K$, a test at $\lfloor Y\rfloor+1$ gives the largest width preserving unimodality under every nonnegative mixture of translates and the largest width ensuring strict growth on the added lower ranks for reciprocal weights. The width formula fails at $K=22$ and the separate sign screen at $K=20$. We give no numerical sufficient threshold for either rule.

## Little $q$-Jacobi zeros at different bases

[Paper](little-q-jacobi-comparison/comparison.pdf) · [Source](little-q-jacobi-comparison/comparison.tex) · [Exact checks](little-q-jacobi-comparison/README.md)

Write the zeros as $X_i=q^{S_i}$. How far can $W=aq(1-bq)/(-\log q)$ shrink when the base increases and $A=aq$ stays fixed, while all the exponents $S_i$ increase? The paper gives bounds uniform in the shape parameters, determines the least factor for each zero in degree two, and tests when the lower bound from the largest exponent is optimal for all zeros. The limiting cases include alternative $q$-Charlier, Meixner and Charlier polynomials.

## [Subpolynomial counts and fixed algebraic surfaces for critical ties of q-super Catalan polynomials](critical-sparsity/)

[Paper](critical-sparsity/sparsity.pdf) · [TeX](critical-sparsity/sparsity.tex) · [Exact calculation](critical-sparsity/check.py)

For every $\varepsilon>0$, the number of [critical ties](critical-ties/) among all pairs $31\le m\le X$, $0\le s\le m$ is $O_\varepsilon(X^\varepsilon)$. This improves the earlier cumulative bound $O_\varepsilon(X^{1/2+\varepsilon})$. Every fixed proper algebraic surface contains only finitely many corresponding triples $(m,s,N)$. For every fixed real algebraic $\alpha$ and $\eta>0$, only finitely many ties satisfy $\lvert s-\alpha m\rvert\le m^{1-\eta}$. Whether any critical tie occurs remains open.

## An effective threshold for multiplier widths of multiset inversion rows

[Paper](multiset-effective/effective.pdf) · [Source](multiset-effective/effective.tex) · [How to reproduce the bounds](multiset-effective/README.md)

This companion to [Critical multiplier widths for multiset inversions](multiset-widths/rounding.tex) proves that 128 letters outside a largest class suffice for the integer width rules and both parity tests, with no restriction on the size of the largest class. Each real comparison has a unique zero on $[0,4\sigma]$ inside its stated window. The paper separates the lower bounds for the integer rules, the sign test at the candidate width and the real crossings. The sharp thresholds remain open.

The [verifier](multiset-effective/verify.py) uses only the Python standard library and exact arithmetic. Its [reference output](multiset-effective/expected.txt) includes six examples at the sufficient bound and three witnesses for the lower bounds.
