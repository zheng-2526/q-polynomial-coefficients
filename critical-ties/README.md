# Sparse critical ties for q-super Catalan polynomials

[Read the paper](ties.pdf) · [TeX source](ties.tex) · [Exact examples](check.py) · [Reference output](expected.txt)

For a fixed integer $m\ge31$, the row consists of the integers $0\le s\le m$. Write

$$
T(q)=\frac{[2m]!\,[2s]!}{[m]!\,[s]!\,[m+s]!},\qquad
[n]!=\prod_{j=1}^n(1+q+\cdots+q^{j-1}),\qquad D=m^2-ms+s^2.
$$

For an integer shift $d\ge0$, let $J_d=\lfloor(D+d)/2\rfloor$. We compare the lower middle coefficient of $(1+q^d)T(q)$ at $J_d$ with its predecessor at $J_d-1$. Their difference is

$$
c_d=[q^{J_d}]\,(1-q)(1+q^d)T(q).
$$

A **critical tie** is $c_N=0$, where $N$ depends on $(m,s)$. For $S_k(n)=\sum_{j=1}^n j^k$, the rounding rule is

$$
\begin{aligned}
 B_k&=S_k(2m)+S_k(2s)-S_k(m)-S_k(s)-S_k(m+s)+1,\\
 Z&=\sqrt{B_2/3}\left(1+\frac{2B_4}{5B_2^2}\right),\qquad
 N=\lfloor Z+1/2\rfloor.
\end{aligned}
$$

When $D+d$ is odd, reciprocity automatically gives equality at $J_d$ and $J_d+1$. For $(m,s)=(32,17)$ we have $D=769$, $N=132$ and $J_N=450$. The coefficients at 450 and 451 agree. The difference between the coefficients at 450 and 449 is $c_N=8{,}872$, so this pair has no critical tie.

## What the bounds count

* **Theorem 1.** For every $\varepsilon>0$, the number of critical ties in row $m$ is $O_\varepsilon(m^\varepsilon)$. The total number of pairs $(m,s)$ with a critical tie and $31\le m\le X$ is $O_\varepsilon(X^{1/2+\varepsilon})$.
* **Theorem 2.** Fix $K>0$. For all sufficiently large $m$ depending only on $K$, every $N(m,s)$ lies in $0\le d\le K m^{3/2}\sqrt{\log m}$, and any tie in that window has $d=N(m,s)$. Counting all pairs $(s,d)$ in a row then gives exactly the critical count. The cumulative counts of triples and critical pairs differ by $O_K(1)$.
* **Lemma 4 and Theorem 5.** A tie in the window determines $d^2/m^3$ to any fixed order in $t=1/m$. For each parity of $D+d$, the resulting formal series in $t$ is transcendental over $\mathbb C((t))(x)$ with $x$ representing $s/m$. The proof uses finite truncations and interpolation determinants. [Habegger's Lemma 22](https://arxiv.org/pdf/1608.04547v1#page=25) also yields the three global covers by algebraic hypersurfaces used in the count.

The [earlier width theorem](https://github.com/zheng-2526/q-polynomial-coefficients/tree/bdc65c84155aa3e9beaf783167aff3bd77a6388b/super-catalan-widths) shows that two universal bounds on the width of a multiplier with nonnegative coefficients differ exactly at a critical tie. One guarantees unimodality. The other also limits the number of maximizing indices to two. The cutoffs agree simultaneously for all $s$ in all but $O_\varepsilon(X^{1/2+\varepsilon})$ rows up to $X$.

Theorem 1(iii) of that note already forces $d=N$ at a tie for $d\le3\sqrt{B_2/12}$ and $m\ge31$. Its Section 7.2 reports no critical ties for $31\le m\le269$. The counting proof here is independent of that finite verification. The bounds leave open whether any critical tie occurs and give no numerical starting row for the larger window.

## Run the examples

With Python 3.10 or later, run the following command in this directory.

~~~text
python -B check.py
~~~

The script uses the standard library. It computes coefficients directly from the factorial quotient, prints the results and compares them line by line with [expected.txt](expected.txt). A mismatch raises an exception. It uses integer square roots to round $Z$ and rational upper and lower bounds for $\log m$ to certify each window endpoint.

At $(m,s,K)=(31,0,3)$ the upper shift is 959 and $N=145$. The three equalities at $d=949,953,957$ all occur below $D=961$. None is critical. Section 1 verifies them by hand from the first eight coefficients.

The script also checks all 365 pairs with $31\le m\le40$. It finds no critical tie there. The following counts include all nonnegative integer shifts in each window. The gap column counts the subset with $d\ge D+4$, where the two coefficients being compared vanish.

| $K$ | Triples giving a tie | Triples in a gap | Pairs $(m,s)$ with at least two ties |
| --- | ---: | ---: | ---: |
| 1 | 0 | 0 | 0 |
| 2 | 0 | 0 | 0 |
| 3 | 53,778 | 52,062 | 324 |

## Rebuild the paper

The bibliography is included in [ties.tex](ties.tex). Run pdfLaTeX twice on a copy of the file in a fresh directory. The source uses the AMS packages, Latin Modern, microtype, geometry, xcolor and hyperref.

~~~text
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error ties.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error ties.tex
~~~
