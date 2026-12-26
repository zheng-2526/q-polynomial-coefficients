# Two central comparisons for unimodality of shifted Gaussian sums

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Reconstruct the tables](check.py) · [Exact output](results.json)

For integers $1\le h\le w$ and $1\le d\le w+1$, put

$$
G={h+w\brack h}_q,\qquad P=(1+q^d)G,\qquad R=PQ,\qquad H=\lfloor\deg(R)/2\rfloor .
$$

Let $Q$ be any nonzero reciprocal unimodal polynomial with nonnegative real coefficients. Extend coefficients by zero outside the support. **$R$ is unimodal exactly when $R_H\ge R_{H-1}\ge R_{H-2}$.** If the lower half has decreases, they begin at offset zero or one from $H$, continue at every second offset, and weakly decrease in size outwards. The first page gives a family in which each comparison decides a different endpoint of the unimodality range.

## Reading guide

- [Pages 1–2](paper.pdf#page=1) state the multiplier theorem and identify earlier results.
- [Pages 3–4](paper.pdf#page=3) explain odd and even intervals and prove the multiplier theorem from Lemma 2. Equation (4) evaluates the two comparisons directly from centered interval weights.
- [Pages 5–7](paper.pdf#page=5) prove the low-height classifications, including the four-row even-shift formula, consecutive triple sums and the ordering of the relevant differences.
- [Pages 8–10](paper.pdf#page=8) prove and tabulate all nonpositive steps of $P$ from degree two through $K=\lfloor(hw+d)/2\rfloor$ when $h\ge5$.
- [Page 11](paper.pdf#page=11) rewrites two families as centered differences and identifies three drops in earlier literature.
- [Page 12](paper.pdf#page=12) deduces the two-row case for products of ordinary intervals from earlier criteria. A change of base illustrates why listing the drops for every single interval is insufficient for arbitrary mixtures.
- [Pages 13–14](paper.pdf#page=13) give the bibliography and links to the cited versions.

## Reproduce the computation

Use Python 3.9 or later with the standard library. From the directory containing these files run

~~~text
python -B check.py --verify
~~~

The program uses one CPU process, requires no network access, and leaves the supplied files unchanged. It recomputes the results before reading the saved JSON. A successful comparison prints a confirmation and the finite counts. To produce a fresh JSON document on standard output, omit the option.

~~~text
python -B check.py
~~~

The proof calculation starts with $(1-q)G(h,0)=1-q$. It reconstructs all first differences by the recurrence on page 9. It treats the initial ranks and the odd-area step separately. Any failure of a strict comparison causes the entire remaining band of that rectangle to be expanded for every shift. The computation uses no preselected exceptions.

| Quantity | Result |
|---|---:|
| Finite rectangles and allowed shifts | 14,752 and 5,925,930 |
| Gaussian steps at ranks 2 through the lower midpoint | 38,406,100 |
| Strict comparisons in equation (11) | 5,907,428 |
| Expanded rectangles and directly checked steps | 51 and 5,712 |
| Negative steps and ties of $P$ | 93 and 31 |
| Distinct exceptional triples | 123 |
| Minimum $P_K-P_{K-2}$ at a negative step | 3 |

The JSON field `nonpositive` contains rows of the form

~~~text
[h, w, d, j, P[j-2], P[j-1], P[j], previous_grid]
~~~

The final Boolean indicates membership in the earlier base cells described on page 9. The starred entries on page 10 have value `false`. The field `early_zeros` lists $[h,w,j]$ for the nine zero steps of $G$ at the tested early ranks. Each `expanded` row gives the height, width and number of failed strict comparisons in equation (11).

The separate `bounded_tests` field reports supplementary checks by the ordinary $q$-Pascal recurrence and direct coefficient arithmetic. The tests cover $1\le h\le8$, $h\le w\le40$, every allowed shift, interval lengths $1$ through $d+1$ and two lengths beyond $\deg P+1$, plus seven explicit multipliers. These checks cover 118,702 interval products and 47,376 other test products, with some factors appearing in both groups. The proofs for arbitrary lengths and real multipliers are algebraic.

## Scope and dependencies

The questions here concern which drops of the translated sum survive an arbitrary multiplier, their order and sizes, and the two comparisons that decide unimodality. For four rows the proof classifies every even shift and describes exactly what an odd-length interval preserves. The sign tables for higher rectangles supply the remaining input.

The real interval expansion appears in [Sun, Wang and Zhang, Theorem 3.1](https://arxiv.org/pdf/1601.05629v1#page=7). For equation (4) see [Pak, Panova and Swanson, Lemma 4.1, equation (11)](https://arxiv.org/pdf/2511.02312v1#page=8) and [Zhou, equation (1.1)](https://arxiv.org/pdf/2408.04433v3#page=2). Linearity extends the identity to signed first differences. The [nine-vertex](https://github.com/Caleshu/math-conjectures/blob/72d7d59d546bd1a7238e563f8fdd4f74b6ffd17c/ResearchNotes/BressoudGoulden/NineVertexSingletonComponents.md#L3-L11) and [ten-vertex](https://github.com/Caleshu/math-conjectures/blob/72d7d59d546bd1a7238e563f8fdd4f74b6ffd17c/ResearchNotes/BressoudGoulden/TenVertexSingletonComponents.md#L36-L46) notes in Caleshu's repository compare interval contributions before combining them with nonnegative weights. Here the sum $P$ can already have several drops. The comparisons at distance two determine their fate under such combinations.

The proof uses Gaussian unimodality and [Smara's written analytic estimates](https://zenodo.org/records/24805344/files/note.pdf#page=8), including [Remark 8.2](https://zenodo.org/records/24805344/files/note.pdf#page=14). The code treats those threshold values as inputs and checks the complementary finite region. No claim of formal verification is made.

### Research notes and earlier computations

For references [3]–[5], the [solved-conjectures collection](https://itsdavis.com/solved-conjectures/) credits [Cinna Davis](https://itsdavis.com/) and GPT-6.2 Astra (an AI model) at the [repository level](https://github.com/1337isnot1337/solved-conjectures/blob/6fc7b596e9ea06cc94b8a5b98a78d5a5e3253f07/README.md#L109-L131). The citation files at [54e5c55](https://github.com/1337isnot1337/solved-conjectures/blob/54e5c55eb18f6d13dbf8c5d60b2d18122140770f/CITATION.cff), [6fc7b59](https://github.com/1337isnot1337/solved-conjectures/blob/6fc7b596e9ea06cc94b8a5b98a78d5a5e3253f07/CITATION.cff) and [0f6b401](https://github.com/1337isnot1337/solved-conjectures/blob/0f6b4011112334b0585ec94b3427da9fb4ca5376/CITATION.cff) agree. References [10]–[16] are research notes in [Caleshu's math-conjectures repository](https://github.com/Caleshu/math-conjectures/blob/72d7d59d546bd1a7238e563f8fdd4f74b6ffd17c/ResearchNotes/README.md). Its [project description](https://github.com/Caleshu/math-conjectures/blob/72d7d59d546bd1a7238e563f8fdd4f74b6ffd17c/README.md#L140) identifies MathResearchLab as a research platform.

[The triangle note's uniform comparison and weak unimodality bound for nine or more rows](https://github.com/1337isnot1337/solved-conjectures/blob/6fc7b596e9ea06cc94b8a5b98a78d5a5e3253f07/research/bressoud-goulden/triangle.md#L9-L51) are prior results. The [equal-multiplicity verifier](https://github.com/1337isnot1337/solved-conjectures/blob/0f6b4011112334b0585ec94b3427da9fb4ca5376/research/bressoud-goulden/check_common.py#L65-L142) already evaluates 85 of the 93 decreases and 28 of the 31 ties. A star only indicates that the position lies outside those base cells. The [earlier Jin–Nebel program](https://github.com/1337isnot1337/solved-conjectures/blob/54e5c55eb18f6d13dbf8c5d60b2d18122140770f/research/jin-nebel/probe.py#L29-L46) forms unsmoothed coefficient arrays covering nine drops and four ties in our tables, including all eight starred drops. At these thirteen positions the shift is even, so that program tests for drops only after multiplication by an even-length interval. The array counts follow by taking $m=h+w$ and either $n=d=h+1$ or $n=d=w+1$ in its range $m\le100$, $n\le\min(m,60)$.

### Four rows

The [difference formulas of Krattenthaler, Kronholm and Marsh](https://arxiv.org/pdf/2510.14124v2#page=12) already include the four-row auxiliary index $i=w+1$ and give the unbounded drop size at $d=2$. In [Stucky, (1) and Theorem 1.2](https://arxiv.org/pdf/1812.04578v3#page=2) take $k=w$, $a=w+2$, $b=w+3$. This gives parity-unimodality of $P(4,w,2)$, compatible with the central drop in the full sequence.

The notes in Caleshu's repository on the [directed triangle](https://github.com/Caleshu/math-conjectures/blob/c19ef28d72c32e369e687a31e4e52c8afa03e30d/ResearchNotes/BressoudGoulden/DirectedTriangles.md#L81-L110) and [four rows](https://github.com/Caleshu/math-conjectures/blob/72d7d59d546bd1a7238e563f8fdd4f74b6ffd17c/ResearchNotes/BressoudGoulden/EqualMultiplicityFive.md#L8-L33) supply low-height comparisons. Their same-parity comparison includes odd $d=w+1$, and their step-two interval argument settles odd-degree $Q$ for even $d\le w$. At even $d=w+1$, [Smara's Theorem 1.3](https://zenodo.org/records/24805344/files/note.pdf#page=3) and [the proof of Proposition 2.4](https://zenodo.org/records/24805344/files/note.pdf#page=4) settle every even interval length. Together these results give the entire four-row case with $\deg Q$ odd. An [archived identity](https://github.com/Caleshu/math-conjectures/blob/72d7d59d546bd1a7238e563f8fdd4f74b6ffd17c/ResearchNotes/SwarmCheckpoints/2026-12-13/BressoudGoulden/FixedPrefixObstructions.md#L26-L39) also gives unimodality at $(d,L)=(w+1,h)$ and $(h+1,w)$.

An equivalent expression for the four-row differences follows from [Orellana et al., Theorem 5.15(2) and Corollary 5.16](https://arxiv.org/pdf/2404.04512v2#page=20). At rank $2w-i$ the chain minima have the form $4^A 2^{2E} 1^{2A+t}$ with $A,E\ge0$, $0\le t\le i$, $t\equiv i\bmod 2$, $t\ne1$. The number for each $t$ is $p(w-(i+t)/2)$, where $p$ counts solutions using twos and threes and is zero at negative arguments. Summing by $p(x)=B(x)-B(x-1)$ gives equation (8).

For the four-row ordering in Section 7, [Smara's bound](https://zenodo.org/records/24805344/files/note.pdf#page=6) implies the comparison for $w\ge123$ by integrality. The same pair for even $d=w+1$ and $w\ge140$ occurs in [Y. Smara's](https://github.com/Krabs-dev/jin-nebel-lean/blob/4ff979e03e58a094f93f3bf74e23bb071e0d5afc/CITATION.cff) [Lean development](https://github.com/Krabs-dev/jin-nebel-lean/blob/4ff979e03e58a094f93f3bf74e23bb071e0d5afc/JinNebel/Height4.lean#L107-L139). Section 7 combines the numerator subtractions exactly for a bound valid at every width.

### Centered differences

Put $P(h,w,d)=(1+q^d)G(h,w)$. Identities (A) and (B) on page 11 give the following connections.

- The first family $P(h,2h-1,2h)$ is the $q$-Kaplansky number $K_q(3h,h)$ by [Ji, (1.5)–(1.8)](https://arxiv.org/pdf/2111.03369v2#page=3). The difference of the two arguments is even, outside Theorem 1.5. [Ji's next example](https://arxiv.org/pdf/2111.03369v2#page=4) gives the failure at $(2,3,4)$.
- For the second family $P(h,2h+4,h+2)$ and odd $h$, [Reiner and Stanton, (2.1) and Theorem 1](https://www-users.cse.umn.edu/~stant001/PAPERS/vicunim.pdf#page=2) give unimodality at their $n=3h+4$, $k=h+2$. [Wu, Theorem 10 and Table 1](https://zenodo.org/records/24150418/files/stanley-zanello-paper4.pdf#page=13) covers $8\le h\le12$ in (A) and $6\le h\le10$ in (B).
- For $(4,7,8)$, set $k=4$, $m=13$, $b=11$ in [Stanley and Zanello, Theorem 2.2](https://arxiv.org/pdf/1711.10033v2#page=3). Their [equation (5)](https://arxiv.org/pdf/1711.10033v2#page=5) gives a drop at degree 17 from 37 to 36.
- The [exception table in the proof of Theorem 12 of Koutschan, Uncu and Wong](https://arxiv.org/pdf/2302.04067v2#page=7) covers $(4,12,6)$ and **the starred $(6,11,12)$**. In (10) set $(\ell,b)=(9,11)$ and $(13,13)$, respectively. These are small widths outside the theorem statement. Their table lists failures. The coefficients on page 11 give 160 to 158 at degree 27 and 818 to 816 at degree 39. This leaves the base-cell count of 85 unchanged.

### Interval products and mixtures

The interval product identity is in [Cheng et al., Proposition 1.5](https://arxiv.org/pdf/1601.03465v1#page=6). For the two-row interval test use [Connelly et al., Proposition 4.5](https://arxiv.org/pdf/2605.12822v1#page=11) and [Schubr's residue formula](https://zenodo.org/records/24692464/files/Unimodality_at_Strides_Two_and_Three.pdf#page=3), or [the ProveIt report, Lemma 4.1 and Theorem 5.1](https://github.com/VladimirReshetnikov/ProveIt/blob/8374aaa798efabe19f469d7b42dff648db365012/docs/reports/log-concavity-and-unimodality/q-integer-product-unimodality/report.tex#L452-L548). The [description of the report](https://github.com/VladimirReshetnikov/ProveIt/blob/8374aaa798efabe19f469d7b42dff648db365012/docs/reports/log-concavity-and-unimodality/q-integer-product-unimodality/README.md#L3) records that it was prepared with ChatGPT. For any product of ordinary intervals the same deduction uses [Schubr's Theorem 1.1](https://zenodo.org/records/24692464/files/Unimodality_at_Strides_Two_and_Three.pdf#page=1) or the ProveIt report. Page 12 checks the support and rules out earlier drops.

The last example on page 12 uses $A=G(4,27)+51q^{40}[29]$ in place of the Gaussian base, at $d=28$. The two bases have identical positions and sizes of drops after multiplication by every single interval. On the altered base, $1+22q+q^2$ passes both comparisons despite a drop at offset three, and $4+89q+4q^2$ gives a larger outer drop. The example lies outside Theorem 1 and explains the role of positive first differences in its proof.

For the separate binomial family $(1+x)^m(1+x^k)$, [Handelman, Theorem 1(b),(d)](https://arxiv.org/pdf/1102.2961v2#page=1) states the threshold $m\ge k^2-3$ for $m,k\ge2$. The [ProveIt report, Theorem 7.1](https://raw.githubusercontent.com/VladimirReshetnikov/ProveIt/8374aaa798efabe19f469d7b42dff648db365012/docs/reports/log-concavity-and-unimodality/q-integer-product-unimodality/report.pdf#page=11) proves the threshold for $m\ge0,\ k\ge2$. Page 2 explains the caveat concerning Handelman's one-comparison condition (c).

## Rebuild the paper

The source embeds the bibliography and uses standard LaTeX packages, including Latin Modern, AMS mathematics, booktabs, geometry, microtype, fancyhdr, xcolor and hyperref. With these installed, run pdfLaTeX twice in a working copy for cross-references.

~~~text
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
~~~

The source depends on no additional figures, input tables or bibliography files. The checks above are independent of TeX.
