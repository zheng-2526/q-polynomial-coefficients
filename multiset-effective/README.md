# An effective threshold for multiplier widths of multiset inversion rows

[Paper (PDF)](effective.pdf) · [LaTeX source](effective.tex) · [Verifier](verify.py) · [Expected output](expected.txt)

This is a companion to [Critical multiplier widths for multiset inversions](https://github.com/zheng-2526/q-polynomial-coefficients/blob/5bb5bf46da6ed2ff7f55e2369e5aa3469d3e82ce/multiset-widths/rounding.tex) (denoted by [R], revision `5bb5bf4`). The integer rules, the corrected Irwin–Hall reference $Y$, the parity branches and the eventual sign screen come from [R]. This paper proves that **$K\ge128$ suffices simultaneously**, with no bound on $N/K$. Here $N$ is the size of the multiset and $K$ counts the letters outside one largest class.

## Using the result

Let $M$ be the inversion enumerator, $D=\deg M$ and $\sigma$ the standard deviation of the inversion count. A width-$d$ multiplier has real nonnegative coefficients on $0,\ldots,d$ and both endpoint weights positive. Interior weights may vanish.

- $W(d)$ requires unimodality of the product for every width-$d$ multiplier.
- $S(d)$ requires unimodality for every reciprocal multiplier of that width and strictly positive first differences at the added lower ranks $D/2<j\le \lfloor(D+d)/2\rfloor$.

Set $J_d=\lfloor(D+d)/2\rfloor$ and $\delta(d)=[q^{J_d}]\,(1-q)(1+q^d)M(q)$. For $K\ge128$ and $0\le d\le4\sigma$ the respective tests are $\delta(d)\ge0$ and $\delta(d)>0$. For $d>4\sigma$ the equal endpoint product fails unimodality. A middle comparison by itself can miss a gap at such widths.

Use (1.2)–(1.3) of the companion to compute $h=\lfloor Y\rfloor$ and $d_0=h+1$, even when $Y$ is integral. Each set of passing widths is an initial interval. To find both maxima one can use the original screen of [R].

| Parity of $D+d_0$ | Branch $b$ | Lower end | Upper end |
|---|---:|---:|---:|
| Even | 1 | $1/5$ | $1/4$ |
| Odd | 2 | $9/20$ | $1/2$ |

If $\sigma(d_0-Y)$ is at or below the lower end, $\delta(d_0)>0$. If it is at or above the upper end, $\delta(d_0)<0$. In the open interval one can always use the exact difference. The two maxima follow from its sign.

| Sign of $\delta(d_0)$ | Maximum for $W$ | Maximum for $S$ |
|---|---:|---:|
| Positive | $d_0$ | $d_0$ |
| Zero | $d_0$ | $h$ |
| Negative | $h$ | $h$ |

The [arithmetic evaluator in R](https://github.com/zheng-2526/q-polynomial-coefficients/blob/5bb5bf46da6ed2ff7f55e2369e5aa3469d3e82ce/multiset-widths/rounding.py) computes the floor and tests for $K\ge4$. The uniform conclusion about the maxima proved here uses $K\ge128$. The six examples in Section 8 cover both parities and all three positions relative to the screening interval.

## What the bound proves

For each fixed branch, the interpolation in Theorem 2 has a unique zero $B_{b/2}$ on $[0,4\sigma]$. The scaled displacement $\sigma(B_{b/2}-Y)$ lies strictly between the corresponding endpoints. Corollary 6 permits moving each end inwards by $1/2500$. The table above retains the original screen for compatibility with [R].

The least possible starting values remain open. The three witnesses have different implications.

| Property required for every list from the starting value onwards | Necessary lower bound | Sufficient upper bound | Witness for the lower bound |
|---|---:|---:|---|
| All integer rules in Theorem 1 | 23 | 128 | $(34,22)$ fails at $h=122$ [R, §6.3] |
| Only the two implications for the sign at $d_0$ | 21 | 128 | An 8207-digit largest class with $K=20$ [R, Proposition 9] |
| Both real branches unique on the specified interval and strictly inside their windows | 56 | 128 | $(55,55)$ has a zero below the lower endpoint for $b=2$ |

The proof estimates the difference of the two remainders at scale $r\tau^3=1/P_2$, which can be arbitrarily small even at fixed $K$. After removal of this factor the first three surviving orders give a signed margin of at least $0.019$ and the combined loss is less than $0.011$. This endpoint argument leaves the asymptotic error constant in [R, (1.9)] unspecified. Section 1.1 and the proof of Lemma 3 give the antecedents for the Fourier estimates, the spline comparison and short shifts.

## Reproduce the finite certificates

In this directory run the following command with Python 3.10 or later and assertions enabled.

```text
python -B verify.py
```

The single entry point uses only the Python standard library. It needs no downloads, network, third-party software, GPU or files from [R]. It computes all bounds with integers and fractions. Displayed upper bounds are rounded outwards by integer division. The run includes full coefficient rows for six $K=128$ examples and the three lower-bound witnesses. For the $K=20$ witness it recovers the two large parameters and computes the entire signed difference by rational partial fractions.

A successful run ends with `All finite certificates passed.` Compare the output line by line with [expected.txt](expected.txt). The following command repeats the run and checks equality independently of line endings.

```text
python -B -c "import pathlib,subprocess,sys; a=subprocess.check_output([sys.executable,'-B','verify.py']); b=pathlib.Path('expected.txt').read_bytes(); sys.exit(0 if a.splitlines()==b.splitlines() else 1)"
```

| Files | Role |
|---|---|
| [arithmetic.py](arithmetic.py), [tails.py](tails.py) | Elementary inequalities, the six grouping ranges and the paired tail for a very large class |
| [central.py](central.py) | Polynomial majorants, integrated errors and Bernstein bounds |
| [algebra.py](algebra.py), [shape.py](shape.py), [shift.py](shift.py) | Hermite transform, the 48 coefficient tests and the higher-order estimates |
| [examples.py](examples.py), [screen.py](screen.py) | Dyadic enclosures, exact rows and the large sign counterexample |
| [verify.py](verify.py) | All comparisons and the total loss |

The finite checks complement the analytic arguments in the paper. In particular, the proof of uniformity beyond $K=128$ uses monotonicity of the tail bounds and nonnegative coefficients after polynomial substitutions.

## Build the paper

Copy `effective.tex` to a fresh build directory. In that directory run the following command three times using pdfLaTeX with the packages listed in the preamble.

```text
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error effective.tex
```

The bibliography is included. The source omits the PDF creation date and trailer ID. Byte-for-byte reproduction assumes a fixed TeX engine, package versions and fonts.
