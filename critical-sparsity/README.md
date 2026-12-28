# Critical ties of q-super Catalan polynomials

[Paper (PDF)](sparsity.pdf) · [TeX source](sparsity.tex) · [Exact calculation](check.py) · [Expected output](expected.txt)

For every $\varepsilon>0$, there are $O_\varepsilon(X^\varepsilon)$ critical ties among all pairs $31\le m\le X$, $0\le s\le m$. Every fixed proper algebraic surface contains only finitely many corresponding triples $(m,s,N)$. Whether a critical tie ever occurs remains open.

## Which coefficients are compared?

Write $[n]!=\prod_{i=1}^n(1+q+\cdots+q^{i-1})$ and

```math
T_{m,s}(q)=\frac{[2m]!\,[2s]!}{[m]!\,[s]!\,[m+s]!},
\qquad D=m^2-ms+s^2.
```

For a nonnegative integer shift $d$ put $J=\lfloor(D+d)/2\rfloor$. A tie means that the coefficients of $(1+q^d)T_{m,s}$ at $J-1$ and $J$ agree. If $D+d$ is odd, the two coefficients at $J$ and $J+1$ agree automatically by symmetry. For example, $(m,s,d)=(32,17,132)$ gives $J=450$. The coefficients at 450 and 451 agree, and the coefficient at 450 exceeds its predecessor by 8,872.

A tie is **critical** when $d=N$, defined using $S_k(n)=\sum_{i=1}^n i^k$ by

```math
\begin{aligned}
 B_k &= S_k(2m)+S_k(2s)-S_k(m)-S_k(s)-S_k(m+s)+1,\\
 N &=\left\lfloor\sqrt{\frac{B_2}{3}}\left(1+\frac{2B_4}{5B_2^2}\right)+\frac12\right\rfloor .
\end{aligned}
```

By the [multiplier width theorem](https://github.com/zheng-2526/q-polynomial-coefficients/tree/5bb5bf46da6ed2ff7f55e2369e5aa3469d3e82ce/super-catalan-widths), the width cutoff for unimodality exceeds the cutoff for unimodality with at most two maximizing indices exactly at a critical tie. Thus the two cutoffs agree for every $s$ in all but $O_\varepsilon(X^\varepsilon)$ rows through $X$.

## Statements and scope

Fix $K>0$ and count all ties in the window $0\le d\le K m^{3/2}\sqrt{\log m}$. For sufficiently large $m$ depending only on $K$, the shift $N$ is in the window and every tie there has $d=N$. The [earlier count](https://github.com/zheng-2526/q-polynomial-coefficients/tree/5bb5bf46da6ed2ff7f55e2369e5aa3469d3e82ce/critical-ties) gave $O_{K,\varepsilon}(X^{1/2+\varepsilon})$ triples through $X$.

| Result | Conclusion within this window |
| --- | --- |
| Theorem 1 | The total through $X$ is $O_{K,\varepsilon}(X^\varepsilon)$ for each $\varepsilon>0$. |
| Theorem 2 | For each fixed nonzero complex polynomial $P$, only finitely many triples satisfy $P(m,s,d)=0$. |
| Corollary 3 | For fixed real algebraic $\alpha$ and fixed $\eta>0$, only finitely many triples satisfy $\lvert s-\alpha m\rvert\le m^{1-\eta}$. |
| Theorem 4 | All sufficiently large ties obey explicit inequalities simultaneously for every reduced direction $a/h\in[0,1]$, even when it varies with the triple. In particular $m/\gcd(m,s)\ge(m/3\,360\,000)^{1/12}$. |

The exceptional sets can depend on the polynomial or slope. The bounds give no numerical starting row and leave open whether the full set of critical ties is finite.

The shift restriction matters even if both coefficients are positive. For $s=0$ or $s\ge3$, cancellation leaves the factors with exponents 1, 2 and 3 in the denominator and none of these in the numerator. Thus the first four coefficients of $T_{m,s}$ are $1,1,2,3$. At $d=D-4$ we have $J=D-2$, and the coefficients at $J-1,J$ are $3+1=2+2=4$ by symmetry. These shifts grow like $m^2$ and eventually exceed every fixed window. The [earlier examples](https://github.com/zheng-2526/q-polynomial-coefficients/tree/5bb5bf46da6ed2ff7f55e2369e5aa3469d3e82ce/critical-ties#run-the-examples) already include $(m,s,d)=(31,0,957)$ in the $K=3$ window. Here $N=145$, so this tie is noncritical.

## Reading guide

- Section 2 defines the formal series for $w=d^2/m^3$ in $x=s/m$ and $t=1/m$. Appendix A proves the uniform expansion at ties, including its error throughout the window.
- Section 3 proves transcendence after an algebraic substitution in $x$. Section 4 uses finite truncations and two auxiliary polynomials to prove Theorem 2 and Corollary 3.
- Section 5 allows the small parameter itself to depend algebraically on a free coordinate, with Laurent series as scalars. Sections 6–8 derive two simultaneous polynomial equations and control groups of points even when the polynomial coefficients vary with the height.
- Appendix B proves Theorem 4 using the expansion through order four and a congruence modulo 5. This argument is independent of both transcendence results.

## Reproduce the finite calculation

From this directory, with Python 3.10 or later, run

```sh
python -I -B -S check.py
```

The script uses the standard library. It calculates the four numerator polynomials for each parity in ascending order, verifies their reciprocity and the six projective values modulo 5, and checks five bounds on the entire interval $[0,1]$ and a derivative at 1. It uses exact rational arithmetic and compares its output with `expected.txt`. The computation concerns only the identities and inequalities in Appendix B. It does not test whether any row contains a critical tie.

## Rebuild the paper

Copy `sparsity.tex` into an empty directory and run

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error sparsity.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error sparsity.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error sparsity.tex
```

The bibliography is included in the source. The source omits PDF timestamps and the trailer ID. With pdfTeX 1.40.28 (MiKTeX 25.12, LaTeX2e 2025-11-01), the second and third passes produced identical bytes in two clean builds. Other engine, package or font versions may change the PDF bytes.
