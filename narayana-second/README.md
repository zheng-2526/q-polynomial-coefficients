# Second sharp constants for the Turán gap of individual q-super Narayana polynomials

[Read the paper](second.pdf) · [LaTeX source](second.tex) · [Finite checks](check.py) · [Certified intervals](results.json)

## The two constants

For integers $m\ge 0$ and $0\le a\le b$, set $[i]=1+q+\dots+q^{i-1}$ and $[n]!=\prod_{i=1}^n[i]$, with $[0]!=1$. Fix one entry
$$
 F_{m,a,b}(q)=
 \frac{[2m]!\,[m+a+b]!\,[a+b]!}{[m]!\,[a]!\,[b]!\,[m+a]!\,[m+b]!}
 =\sum_{j=0}^{D} f_jq^j,\qquad D=m^2+2ab .
$$
At $1\le j<D$ let $r=\min(j,D-j)$ and $\Gamma_j=1-f_{j-1}f_{j+1}/f_j^2$.
Choose the real tilt $t$ giving mean $j$ to the law proportional to $f_i e^{-ti}$.
Write $V$ for its variance and $V_0$ for the variance at zero tilt. Compare
$$
 X=V_0\Gamma_j,\qquad Y=V\Gamma_j,\qquad
 V_0=\frac{m^2(2m+1)+2ab(m+a+b+1)}{12}.
$$
A tail imposes $r\ge K$ for a positive integer $K$, with no upper bound on the polynomial parameters. A sharp constant is the limit of the tail infima as $K$ tends to infinity.

The [companion paper](https://github.com/zheng-2526/q-polynomial-coefficients/tree/bdc65c84155aa3e9beaf783167aff3bd77a6388b/narayana-curvature) gives the first constant $1/24$ outside the two exceptional families $(m,a)=(0,2),(2,2)$. Exclude both families and delete exactly the two reflected positions $r=b+1$ for $(m,a)=(2,1)$. Call what remains $\mathcal A$. Also consider $\mathcal A^+$ obtained by deleting $r=b+1$ for $(m,a)=(3,1)$.

Let $z_*>0$ solve $1/z_*-1/(e^{z_*}-1)=1/4$. Theorem 1 gives

| Set | Sharp constant for $X$ | Sharp constant for $Y$ |
| --- | --- | --- |
| $\mathcal A$ | $d=8/75$ | $c=3(3-8/z_*)/28=0.082903456\ldots$ |
| $\mathcal A^+$ | $u=1/7$ | $c$ |

Along sequences in $\mathcal A$ with $r\to\infty$, $X\to d$ if and only if eventually $(m,a)=(3,1)$ and $r=b+1$.
On either set, $Y\to c$ exactly when eventually $(m,a)=(4,2)$, $r$ is odd and $r/b\to1$. These are also precisely the sequences approaching $u$ on $\mathcal A^+$.

On every sufficiently deep tail the $X$ infimum equals the corresponding sharp constant and is unattained. The tests with $Y<c$ are exactly the reflected pairs
$$
 P_b=\{(4,2,b,b-1),(4,2,b,3b+17)\},\qquad 6\mid b.
$$
The $Y$ minimum occurs only at the first such pair, with $b_0=6\lceil(K+1)/6\rceil$.

**There is no numerical upper bound on the required cutoff in the paper.**
The example $(4,2,355,353)$ forces $K\ge354$ for the sign classification. It does not establish sufficiency.

## Weighted means and support

For $0\le\theta\le1$ the arithmetic mean is $(1-\theta)X+\theta Y$.
On $\mathcal A$ the limiting family changes at $\theta_0=0.6036405\ldots$.
The sharp constant ceases to be an eventual strict lower bound at $\theta_1=0.9776218\ldots$.

On sufficiently deep tails, $X>0$ and $Y>0$. For real $p\ne0$ use $((1-\theta)X^p+\theta Y^p)^{1/p}$ and at $p=0$ use $X^{1-\theta}Y^\theta$.

- Theorem 7 classifies convergence and strictness for fixed order and weight.
- Theorem 8 gives one cutoff for all real orders and weights. It locates every minimizing pair, including ties between consecutive pairs, and specifies when the infimum is unattained.
- Corollary 11 treats the image set of either sufficiently deep tail and its closure. For a fixed reference point at the origin and $1\le p<\infty$, the least common power for positive weights to select every nondominated vector is $p_+=135.7016823\ldots$. At this order each vector is uniquely selectable with its own weights. An actual minimizing vector still has two reflected preimages. The closure adds $(u,c)$ to the nondominated list and also $(d,d)$ for $\mathcal A$.
- Corollary 12 concerns finite prefixes of the nondominated vectors on such a tail. If the prefix contains at least two vectors, adjoining the limit vector $(u,c)$ raises the least order $p\ge1$ at which each vector can be selected by its own positive weights, with ties allowed. For a prefix of one vector the least order is $1$ with or without $(u,c)$. The last table in Appendix A gives a three-vector example at $b=132000$.

## Reproduce the finite checks

Use Python 3.9 or newer with the standard library and assertions enabled.
Run in this directory.

~~~sh
python -I -B check.py --verify
python -I -B check.py
~~~

The first command recomputes the certificates and compares them with [the JSON file](results.json). The second prints the same data. Neither command writes files.
A failed assertion or a comparison too close to decide stops the program.

The calculations use integer intervals on a grid of spacing $10^{-80}$ with outward rounding, together with exact rational arithmetic. Decimal endpoints in the JSON file are strings. No binary floating-point computation decides an inequality.

- The program checks the Taylor enclosures for $z_*$, the coefficients of the analytic expansion and the signs at the critical orders. It also checks the shorter decimal bounds used in Appendix A.
- For $2\le b\le80$ it verifies all 14,299 coefficients for $(m,a)=(4,2)$ against formal division of the factorial ratio. It also checks 75 triples for $(m,a)=(3,1)$ and $6\le b\le80$.
- Bisection in $q=e^{-t}$ bounds the variance at the required mean for each finite example. The two coordinates and all three coefficients are reported for five tests.
- At $b=42000,132000,12000000$ the program compares consecutive slopes for orders 135 and 136. For the middle example it also tests positive weight ratios selecting each of the three vectors at order 135 and each of the four vectors, including the limit, at order 136. Slope ratios avoid rounding very small positive weights to zero.

These checks certify the stated finite examples and numerical bounds. The tail classification uses the analytic arguments in the paper.

## Compile the paper

Use pdfLaTeX with Latin Modern, the AMS packages, booktabs, microtype, geometry, xcolor, fancyhdr and hyperref. The bibliography is included in the source. In a clean directory containing the source, run

~~~sh
pdflatex -no-shell-escape -halt-on-error second.tex
pdflatex -no-shell-escape -halt-on-error second.tex
~~~
