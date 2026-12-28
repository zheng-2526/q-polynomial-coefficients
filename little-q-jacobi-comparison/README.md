# Comparison factors for logarithmic zeros of little $q$-Jacobi polynomials

[Read the paper (PDF)](comparison.pdf) · [LaTeX source](comparison.tex) · [Exact checks](verify.py) · [Expected output](expected.txt)

For a fixed degree $n$, write the zeros in decreasing order as $X_i=q^{S_i}$, so the exponents increase with $i$. Put $t=-\log q$, $A=aq$ and $W=A(1-bq)/t$. Given $0<q_1<q_2\le1$, how small can $\rho>0$ be while ensuring

$$
S_i(q_1,A,W)<S_i(q_2,A,\rho W)
$$

for every $0<A<1$ and $W>0$? This changes $a$ and $b$ with the base and allows negative $b$. The same results apply separately at $A=0$ with $W>0$ independent, giving alternative $q$-Charlier polynomials. At $q_2=1$ the exponents on the right are the ordered Meixner or Charlier zeros.

## Results

* **Theorem 1** gives an explicit sufficient factor for all indices and a necessary lower bound for each index. For $n>1$ the sufficient factor is strictly smaller than $(q_1/q_2)^{n-1}$. Corollary 7 shows that $n-1$ is the largest exponent in a pure power that works for every pair of bases.
* **Theorem 2** tests whether the lower bound from the largest exponent is sufficient for all indices. In that case it is the least factor. With $[n]_q=1+q+\cdots+q^{n-1}$, the candidate is

$$
\rho_0=\left(\frac{q_1}{q_2}\right)^{n-1}\frac{[n]_{q_1}}{[n]_{q_2}}.
$$

For $n\ge2$ the test is $\mathcal R_n(-\log q_1)\le\mathcal R_n(-\log q_2)$, where

$$
\mathcal R_n(t)=\frac{t}{\sinh t}\,\frac{n}{n-1}\,
\frac{1-e^{-(n-1)t}}{1-e^{-nt}},\qquad \mathcal R_n(0)=1.
$$

For example, for $(q_1,q_2)=(q^2,q)$ this reduces to $q^n\le(1-q)/(1+q)$. At $q=3/4$ the candidate fails in degrees two through six and is optimal from degree seven onward.

* **Theorem 3** determines the least factor in degree two for each index. It is $K_i(q_1)/K_i(q_2)$, with

$$
K_1(q)=q^{3/2}\sqrt{\frac{-\log q}{1-q}},\qquad
K_2(q)=q(1+q)/2,\qquad K_1(1)=K_2(1)=1.
$$

The larger of the two ratios is the least factor for both. Degree one has least factor $1$. When $n\ge3$ and the test fails, the paper rules out $\rho_0$ and gives distinct upper and lower bounds. The exact optimum in that region is left open.

## Reproduce the examples

Run the following commands in this directory using Python 3.9 or later. The script uses only the standard library. The second command checks the complete output with line endings normalized.

~~~sh
python -I -B verify.py
python -I -B -c "from pathlib import Path; import subprocess,sys; out=subprocess.check_output([sys.executable,'-I','-B','verify.py'],text=True); sys.exit(0 if out==Path('expected.txt').read_text(encoding='ascii') else 'Output mismatch')"
~~~

The script verifies both strict reversals in Section 8 and encloses six critical bases with rational bounds on logarithms. It also checks the adjacent ratios in 696 cases with bases $(q^2,q)$. For degree two, choosing $q=h^2/(2-h^2)$ makes both optimal ratios rational for rational $h$ in $(0,1)$. Dyadic bounds on square roots certify 144 strict comparisons at the optimal ratios and 24 reversals when the ratios are multiplied by $0.999999$. These finite checks supplement the analytic proofs.

## Rebuild the paper

Copy only [comparison.tex](comparison.tex) into an empty directory and run the following command three times there to resolve all references and bookmarks.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error comparison.tex
~~~

A standard pdfLaTeX distribution with Latin Modern, AMS packages, geometry, booktabs, microtype, xcolor, titlesec, fancyhdr and hyperref suffices. The bibliography is in the source. No external data files are needed.

## Two special cases of the pure-power comparison

For $A=0$ and $n\ge2$, set $u=\sqrt q$, $t=-\log q$ and $Y=q^{n-1}W$. At the levels $S_i=n-1/2$ and $S_i=n+1/2$, the corresponding weights satisfy $tY=\zeta(u)^2$, where $\zeta$ runs through the positive zeros of the discrete $u$-Hermite II polynomials of degrees $2n$ and $2n+1$, respectively. This follows from (28) and [Mezlini and Ouled Azaiez, (3.11)](https://arxiv.org/pdf/1711.00434v3#page=7) at $\alpha=-1/2$. For each ordered zero, [Peixoto, Theorem 5.26, (76)](https://arxiv.org/pdf/2612.23216v2#page=34) shows that $u\zeta(u)^2/[2(1-u)]$ decreases with $u$. Multiplying by $2(1-u)/(ut)$, whose derivative is strictly negative, gives $dY/dq<0$ along each level. By (16), this recovers the positive derivative of $S_i$ at fixed $Y$ in Corollary 7 at these levels. The uniform optimality results in Theorems 2 and 3 require further estimates. For the general recurrence method in Appendix A, [Peixoto, Remark 4.1](https://arxiv.org/pdf/2612.23216v2#page=6) explains how his eigenvalue derivative identity specializes to Ismail’s formula (2.12) from 1987.
