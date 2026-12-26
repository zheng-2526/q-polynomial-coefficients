# Exact multiplier widths for unimodality of q-super Catalan polynomials

[Read the paper](widths.pdf) · [TeX source](widths.tex) · [Exact test](widths.py) · [Analytic constants](bounds.py) · [Reference output](expected.txt)

For integers $0\le s\le m$, write

$$
T(q)=\frac{[2m]!\,[2s]!}{[m]!\,[s]!\,[m+s]!},\qquad
[n]!=\prod_{i=1}^n(1+q+\cdots+q^{i-1}).
$$

The width $d$ of a nonzero nonnegative multiplier $P$ is the difference of the largest and smallest exponents with positive weight. Interior gaps and asymmetric weights are allowed. A mode is an index with maximal coefficient.

## One exact comparison

For **$m\ge31$**, Theorem 1 computes two integers. The guarantee at a given width and the guarantee at every width up to it have the same cutoffs.

* $d\le L$ exactly when every such $TP$ is unimodal.
* $d\le L_{\rm s}$ exactly when every such $TP$ is unimodal with at most two modes.

At $d>L$, the equal endpoints $1+q^d$ witness failure. Some other multipliers of that width still work. For the reciprocal subclass the stronger guarantee includes strict growth from the old center to the lower middle of the product, as specified in (1.6).

From this directory, with Python 3.10 or later, run

~~~text
python -B widths.py 31 0 145
python -B widths.py 32 17 132
~~~

The first query gives $N=145$, $J_N=553$, $c_N=-525085646$ and $L=L_{\rm s}=144$. Both guarantees fail at 145. The second gives $N=132$, $J_N=450$, $c_N=8872$ and $L=L_{\rm s}=132$. Both guarantees hold at 132. Omit the final argument to obtain just the decision record. To use the functions directly, run Python in this directory.

~~~python
from widths import critical_widths, guaranteed

result = critical_widths(31, 0)
print(result.N, result.J, result.difference, result.L, result.Ls)
print(guaranteed(31, 0, 144))  # (True, True)
print(guaranteed(31, 0, 145))  # (False, False)
print(guaranteed(32, 17, 132)) # (True, True)
~~~

Both functions require integers with $0\le s\le m$ and $m\ge31$. Swap unsorted parameters first. The width must be a nonnegative integer. Invalid queries raise a ValueError. At $(30,8)$ the candidate 128 has positive central difference, yet the previous difference is negative. The one-comparison rule is invalid there.

The program rounds $Y$ in (1.3) using integer square roots. It compares adjacent coefficients at $J_N$ in $(1+q^N)T$. The signed difference involves up to four coefficients of $T$. A zero would give $L=N$ and $L_{\rm s}=N-1$. No such equality occurred for $31\le m\le269$. Its occurrence beyond that range is left open. For a single query the implementation builds coefficient lists by the recurrence in Section 7.1, using $O(m^3)$ integer additions or subtractions and $O(m^2)$ live integers. Once the two cutoffs are known, any number of widths can be tested against them.

## Reproduce the proof

Both programs use the Python standard library, one process and exact arithmetic. The only data file they read is the bundled expected.txt for verification. They use no network and write no result files. Use the commands in order.

~~~text
python -B bounds.py
python -B widths.py --examples
python -B widths.py --verify
~~~

The first command verifies the numerical inequalities used after the analytic estimates and reductions to endpoints in the paper. The second runs the short examples. The third includes those examples, recomputes the finite proof and compares its output line by line with [expected.txt](expected.txt). A discrepancy raises an exception. The full run can take several minutes on one CPU core.

| Result | Direct finite range in $m$ | Analytic proof from |
|---|---|---|
| Exact cutoffs and all equal shifts | 31 through 269 | 270 |
| Sufficient width $2\sqrt{\operatorname{Var}(T)+1/12}$ | 19 through 179 | 180 |
| Optimal constant times $m^{3/2}$ | 17 and 18 | Follows from the preceding bound for all $m\ge19$ |
| Earlier equal-weight thresholds | 19 through 30 | Follows from Theorem 1 for all $m\ge31$ |

Overlapping variance triangles are checked by inclusion in the exact-cutoff triangles. There are 36,089 pairs in the latter calculation, 103,206,764 central signs and 68,977,288 row tests covering 80,030,999,885 ordered comparisons. The summary digest uses SHA-256 of ASCII lines containing $m,s,N,\lfloor3M\rfloor,L$ as comma-separated decimal integers, in increasing lexicographic order of $(m,s)$, with a single LF after each line. The digest is a convenience for independent comparisons. All proof checks operate directly on integers.

The paper uses coefficient nonnegativity from [Warnaar and Zudilin, Proposition 2](https://arxiv.org/pdf/1003.1999#page=4) and weak unimodality of the unshifted kernel from [Qin, Theorem 1.1](https://arxiv.org/pdf/2611.38062v1#page=2). The finite checks concern the additional claims of the paper.

## Rebuild the PDF

The source contains the bibliography. In a fresh directory containing a copy of [widths.tex](widths.tex), use a standard TeX installation with pdfLaTeX, AMS packages, Latin Modern, microtype, booktabs, enumitem, geometry, xcolor and hyperref.

~~~text
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error widths.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error widths.tex
~~~

The resulting PDF includes the proofs and a description of the finite calculations. No figures, data tables or other manuscripts are needed for compilation.
