# Critical multiplier widths for multiset inversions

[Paper](rounding.pdf) · [TeX source](rounding.tex) · [Evaluator](rounding.py) · [Finite checks](examples.py) · [Small counterexamples](short_examples.py) · [Sign screen at K = 20](screen20.py)

How far apart can translates of a multiset inversion row be if every nonnegative mixture must be unimodal? Width is the distance between the extreme shifts of positive weight. Let $N=\sum_i n_i$, $n=\max_i n_i$, $K=N-n$ and let $\sigma$ be the standard deviation of the inversion count.

The main estimate compares the remainders in the standardized discrete and continuous root expansions. For each parity their difference is $O((K/N)^2 K^{-4})$ as $K$ grows, uniformly over finite lists of at least two positive integer class sizes. **There is no bound on $N/K$.** For the specific reference $Y$ in (1.5), built from the exact Irwin–Hall inflection point and a cumulant correction, both real thresholds have a positive correction of sharp order $1/\sigma$ with a uniform remainder $O(1/(\sigma K))$. Theorem 2 gives sharp limiting bounds and two-sided stability estimates for the shape term.

For all sufficiently large $K$, Theorem 1 converts this estimate into an integer decision valid at all widths. It gives the largest width for arbitrary nonnegative weights and the largest width guaranteeing unimodality and strict growth on the added lower-half ranks for reciprocal weights.

## Three different guarantees

- **Arithmetic for $K\ge4$.** The evaluator computes $\lfloor Y\rfloor$, the comparisons with the screening endpoints and, on request, the complete signed first difference exactly.
- **Maximal widths for $K\ge K_0$.** At $(34,22)$ the candidate difference is negative but the preceding width also fails. This forces $K_0\ge23$.
- **Sign screen for $K\ge K_{\rm scr}$.** Outside the open screening interval the table below predicts the strict sign of the candidate difference. A two-class example at $K=20$ forces $K_{\rm scr}\ge21$.

The bounds 23 and 21 are necessary. We prove no numerical sufficient value for either threshold. Using the screen to return both maxima requires $K\ge\max(K_0,K_{\rm scr})$.

## Reproduce the checks

Use Python 3.9 or later and the standard library in this directory. No packages, network connection or input files from elsewhere are needed.

~~~text
python -B examples.py --verify
python -B short_examples.py
python -B screen20.py
~~~

The first command verifies the algebra and the original finite examples, including a 5,001-digit input. It compares the complete transcript with [expected.txt](expected.txt) after normalizing line endings and prints **All checks matched expected.txt.** on success. The second command certifies the two additional examples in Section 6.3 and prints [short_examples.txt](short_examples.txt). The third verifies Proposition 9 in Section 6.4. Each command exits with a nonzero status on a failed check.

- [certificate.py](certificate.py) checks the cumulant factors, formal root residual through weight three and screening margins using exact rationals. The residual has degree bounds $3,1,1,1$ in the four coordinates, so a grid of 32 points suffices. The two-variable polynomials in Section 5 are reconstructed by integer interpolation on the complete $13\times7$ grid, including the coefficients that vanish. The code checks the cleared expressions against the original rational functions at all these points.
- [examples.py](examples.py) constructs coefficient rows by Gaussian Pascal recursion and convolution. It checks every adjacent comparison needed in the six examples of Section 6.3, verifies both failure parities and tests the small counterexample $(22,18)$. The option `--long` adds a 5,001-digit input through the command line program's standard input. The entire signed result is checked by inclusion-exclusion on 512 subsets. The printed bit lengths and residues are a compact record of that test.
- [short_examples.py](short_examples.py) uses integer signs of the differentiated spline and integer square roots to enclose $Y$. It builds the two rows by the Gaussian recurrence, checks all potentially conflicting pairs of columns at the proposed weak maxima and tests every reflection orbit through the proposed strict maxima. Negative differences in both parities exclude larger widths.
- [screen20.py](screen20.py) reconstructs the 8,207-digit largest class from the stated continued fraction. It verifies a rational enclosure for the root, certifies the prefix and checks all 209 initial coefficients needed for an exact quasipolynomial identity. It then computes the full signed difference. Its compact output is

~~~text
K = 20, n has 8207 digits, d = floor(Y)+1, 20*n+d odd
449974394898487011 <= 10^18*sigma*(d-Y) <= 449974394898487012
delta < 0, 408844 bits, residue modulo 1000000007 = 718645296
~~~

The residue identifies the computation. The sign check uses the complete integer. The finite examples certify only their stated instances. The paper proves the analytic estimates and the passage to unbounded $K,N$.

## Evaluate the formula

~~~text
python -B rounding.py 81 15 5 2
python -B rounding.py 17 5 2 --audit
python -B rounding.py 0x1000000000000031 9 2 1
~~~

[rounding.py](rounding.py) accepts two or more positive class sizes, in any order. Use decimal, hexadecimal with prefix `0x` or binary with prefix `0b`. With `--stdin`, enter whitespace-separated sizes on standard input instead of supplying positional arguments. Long decimal input is read in blocks. Integers wider than 1,024 bits are returned in JSON as signed hexadecimal strings. For these fields use `int(value, 16)` in Python.

The first command gives $h=254,\ d_0=255,\ J=1076,\ \eta=1/2$ and $\delta(d_0)=2499401622337105$. Section 6.3 independently certifies both maxima as 255 for this instance.

The rule uses the exact positive interior inflection point of the standardized sum of $K$ independent continuous uniforms. With $Y$ from (1.5), let $h=\lfloor Y\rfloor$ and $d_0=h+1$. For sufficiently large $K$, testing the central first difference $\delta(d_0)$ at this single width gives the two maxima

$$
h+\mathbf1_{\{\delta(d_0)\ge0\}},\qquad h+\mathbf1_{\{\delta(d_0)>0\}}.
$$

The screen can avoid computing this difference. Choose the row by the parity of $D+d_0$, with $D$ the degree of the original row.

| Parity | Lower endpoint | Upper endpoint |
| --- | ---: | ---: |
| Even | $1/5$ | $1/4$ |
| Odd | $9/20$ | $1/2$ |

For $K\ge K_{\rm scr}$, compare $\sigma(d_0-Y)$ with the two entries. At or below the lower endpoint $\delta(d_0)>0$. At or above the upper endpoint $\delta(d_0)<0$. If also $K\ge K_0$, both maxima are $d_0$ in the first case and $h$ in the second. In the open interval evaluate the difference and apply the formula above for $K\ge K_0$. The table leaves room for the error term in (1.9). The sharper limiting constants in Theorem 2 do not serve as finite cutoffs.

The JSON fields `conditional_max_W` and `conditional_max_S` implement this asymptotic rule. When the window skips the discrete test, `delta` is null unless `--audit` requests the exact comparison anyway. A conflict in audit mode gives a warning and null values for both predictions. Agreement alone supplies no finite proof of the width theorem. The second command illustrates a conflict. Its two maxima are 34 and 33 by the separate finite certificate.

Here a conflict refers to the screened prediction. It does not by itself refute the formula using the exact difference. The bit bound in Proposition 8 is polynomial in **numerical** $K$ and the binary length of $N$. A large $K$ can still be expensive. The discrete test may involve several coefficient extractions. Selecting the candidate width also requires comparisons with the continuous spline.

## When a correct sign is insufficient

~~~text
python -B rounding.py 34 22 --audit
python -B rounding.py 16 15 --audit
~~~

Both commands set `screen_agrees_with_delta` to `true`. The last column comes from the independent [short certificate](short_examples.py).

| Sizes | $h$ | $\delta(h)$ | $\delta(h+1)$ | Conditional maxima | Certified $(\max W,\max S)$ |
| --- | ---: | ---: | ---: | --- | --- |
| $(34,22)$ | 122 | $-6291$ | $-76723768$ | $(122,122)$ | $(121,121)$ |
| $(16,15)$ | 52 | $318$ | $-100$ | $(52,52)$ | $(51,52)$ |

At $(34,22)$ both equal endpoint products drop at rank 435. At $(16,15)$ the reciprocal strict condition holds at width 52, yet the multiplier $136+135q^{52}$ gives first differences $-16534$ and $793$ at ranks 143 and 144. The drop followed by a rise disproves $W(52)$. A different example, $(22,18)$ at width 76, already has an earlier descent at rank 233 despite a positive difference at the lower middle.

## Error and scope

The two real thresholds $B_\eta$ use $\eta=1/2$ in the even case and $\eta=1$ in the odd case. Theorem 2 gives
$$
B_\eta=Y+\frac{1}{\sigma}\left(\frac{1+4\eta^2}{12}+\frac{\Phi}{6}\right)+O\!\left(\frac{1}{\sigma K}\right).
$$

Here $\sigma$ is the standard deviation and $\Phi$ is the shape function in (1.7). The error $B_\eta-Y$ has sharp order $1/\sigma$. Remove one largest class and set $t=n/K$, $p_i=n_i/K$ for the remaining sizes, $p=\max p_i$ and $S_3=\sum p_i^3$. The two-sided bounds in (1.11) quantify the gaps in the shape function.

$$
\Phi-\frac{247}{875}\asymp(1-p)+\frac{(t-1)_+}{1+t},\qquad
\frac{1286}{2625}-\Phi\asymp(1+t)^{-2}+S_3.
$$

Two equal classes attain the lower shape bound. A class of size $K^2$ with $K$ singletons approaches the upper bound. The bounds apply to the shape term, with an additional uniform $O(1/K)$ in the scaled real error $\sigma(B_\eta-Y)$.

## Related results

- [Two central comparisons](https://github.com/zheng-2526/q-polynomial-coefficients/tree/bdc65c84155aa3e9beaf783167aff3bd77a6388b/shifted-gaussians) treats an equal pair of Gaussian translates times a reciprocal unimodal factor for shifts through the longer side plus one. Grouping classes gives this factorization for multiset words.
- [Super Catalan widths](https://github.com/zheng-2526/q-polynomial-coefficients/tree/bdc65c84155aa3e9beaf783167aff3bd77a6388b/super-catalan-widths) already gives an effective one-comparison criterion and the reciprocal strict band for that family. [Sparse critical ties](https://github.com/zheng-2526/q-polynomial-coefficients/tree/6b83691f68110fe3f09281d967c1582607a27168/critical-ties) bounds its tie counts and expands its critical equation at equality to arbitrary fixed order.
- [Kravatskiy](https://github.com/alexlegeartis/MathNotSlop/blob/b82c5ea52d578ca3d11f2c58c874a455a8af21d8/results/probability-and-statistics/canfield-janson-zeilberger-mahonian-uniform-fourier/note.tex) proves the unrestricted local limit estimate, sharp fixed-order Fourier decay, Gaussian differences and central Jensen limits. Together with [Canfield, Janson and Zeilberger](https://arxiv.org/pdf/0908.2089v1) this gives the individual weighted tails needed here.
- [Billey, Konvalinka and Swanson](https://arxiv.org/pdf/1905.00975v1) give the Irwin–Hall weak limit for fixed $K$. [Fang, Du and Cui](https://doi.org/10.1371/journal.pone.0031505) record the variance-matched uniform sum for the two-class rank-sum problem. For fixed $K\ge5$, the [fixed-diagram appendix](https://github.com/1337isnot1337/solved-conjectures/blob/b470ba2b694edcd484b356eee2d20dea5f9e40a5/research/bks-tableau-unimodality/FIXED.md) also gives the interior local limits through second differences, by the hook case and convolution.
- [Fix and Hodges](https://oeis.org/A000601/a000601.pdf) give the two-class grouping used in Section 6.2 after two backward differences of their cumulative counts. Their rank-sum distribution approximation already contains the three coefficients noted in Section 4.3.

## Build the paper

Use a LaTeX installation with Latin Modern, AMS packages, microtype, booktabs, enumitem, geometry, xcolor and hyperref. The source includes the bibliography.

~~~text
pdflatex -interaction=nonstopmode -halt-on-error rounding.tex
pdflatex -interaction=nonstopmode -halt-on-error rounding.tex
~~~
