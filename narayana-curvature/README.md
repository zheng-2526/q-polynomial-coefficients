# Sharp interior log-concavity for individual q-super Narayana polynomials

[Read the paper](narayana.pdf) or [inspect the LaTeX source](narayana.tex).

## Main result

For integers $m\ge 0$ and $0\le a\le b$, use the conventions

```math
[i]=1+q+\cdots+q^{i-1}\quad(i\ge 1),\qquad [n]!=\prod_{i=1}^n[i],\qquad [0]!=1.
```

Fix one q-super Narayana polynomial

```math
F_{m,a,b}(q)=\frac{[2m]!\,[m+a+b]!\,[a+b]!}{[m]!\,[a]!\,[b]!\,[m+a]!\,[m+b]!}
=\sum_{j=0}^{D}f_jq^j.
```

Its degree and the relative Turán gap at an interior index $j$ are

```math
D=m^2+2ab,\qquad \Gamma_j=1-\frac{f_{j-1}f_{j+1}}{f_j^2}.
```

Choose the real tilt $t$ for which the exponent $J$ has mean $j$
under the law

```math
\mathbb{P}_t(J=i)=\frac{f_i e^{-ti}}{F_{m,a,b}(e^{-t})}.
```

Write $V$ for the variance of $J$ under this law. The original
variance at zero tilt is

```math
V_0=\frac{m^2(2m+1)+2ab(m+a+b+1)}{12}.
```

Except for $(m,a)=(0,2)$ and $(m,a)=(2,2)$, one absolute integer
$K$ works for all entries. At every $K\le j\le D-K$,

```math
\Gamma_j>\frac{1}{24V}\ge\frac{1}{24V_0}.
```

In the two excluded families, the gap is negative at every odd
index from 1 through $b-1$.

For sequences outside these families with both $j$ and $D-j$
tending to infinity, the following conditions are equivalent.

- $V\Gamma_j$ tends to $1/24$.
- $V_0\Gamma_j$ tends to $1/24$.
- Eventually every term has $m=2$, $a=1$ and $j=D/2\pm 1$.

Both constants are therefore optimal. A square example forces
$K\ge 36$ for the quantitative bound. **The proof gives no numerical
upper bound on the cutoff.**

## Reproduce the finite checks

Run these commands in this directory with Python 3.9 or newer.
The program uses only the standard library and writes no files.

```sh
python -I -B check.py --verify
python -I -B check.py
```

The first command compares a fresh computation with the
[exact summary](results.json). The second prints the summary on
standard output. A failed check or unresolved comparison raises
an error. All decisions use integers or exact fractions.

[The program](check.py) recovers candidate coefficients by evaluating
the factorial ratio at a large integer base. It then verifies the
entire polynomial identity after clearing the paired factors.
It also checks the total mass, symmetry, positivity and second
central moment. An independent Gaussian binomial recurrence
verifies the square examples and the support of the Catalan factor
for $0\le m\le 32$.

The sample is the union of four sets of triples.

- $0\le m\le 20$ with $a=b=0$.
- $0\le m\le 10$ with $1\le a\le b\le 10$.
- $0\le m\le 10$ with $1\le a\le 3$ and $b$ equal to 17, 32 or 63.
- $m=2$ with $a=1$ and $b$ equal to 128, 255 or 512.

On the 24 excluded triples the program checks the exact negative
difference at every odd index from 1 through $b-1$. On the other
704 triples it classifies all 39,950 positions from 1 through
$\lfloor D/2\rfloor$. The farthest failures in this sample have
distance 31 for the strict sign and 35 for each variance bound.

For the tilted test, the program first uses the two variance bounds
in equation (2.4). It decides the remaining cases by subdividing
$0\le q\le 1$ at dyadic rationals. At $q=u/v$ it evaluates the
integer sums

```math
S_k=\sum_{i=0}^D i^k f_i u^i v^{D-i},\qquad k=0,1,2.
```

The tilted mean is $S_1/S_0$ and the variance is
$(S_2S_0-S_1^2)/S_0^2$. Both increase with $q$ on this interval
for this family. A trial mean below the target certifies a lower
bound on the desired variance. A mean above the target gives an
upper bound. Variance monotonicity follows from the ordered pairs
in Section 2. Reciprocity alone gives only the lower inequality
in (2.4).

The analytic proof of the uniform theorem is independent of the
scan. The finite obstructions in Section 2 can also be reproduced
from the displayed rectangle recurrence alone.

## Compile the paper

Use a LaTeX installation with pdfLaTeX, Latin Modern, the AMS
packages, microtype, booktabs, geometry, xcolor, fancyhdr and
hyperref. The bibliography is included in the source. Run twice
in a clean directory containing the source.

```sh
pdflatex -no-shell-escape -halt-on-error narayana.tex
pdflatex -no-shell-escape -halt-on-error narayana.tex
```
