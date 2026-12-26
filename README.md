# Coefficients of q-polynomials

The generating polynomial for partitions in an $m\times m$ square appears as $T_{m,0}$, $F_{m,0,0}$ and $G(m,m)$ in the three papers below.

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
