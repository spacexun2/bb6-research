# The finite-budget curve for minimum-mass switching components with polynomial slopes

**Pre-release candidate for independent external review.** This draft is on the review branch only. It has not been merged into `main` or uploaded to Diderot.

[Read the preprint](note.pdf) · [LaTeX source](note.tex) · [Exact square-slope checks](verify_order48_right.py) · [Earlier paper and companion scripts](../006-polynomial-slopes/)

For each fixed polynomial in the setting of the earlier paper, the draft gives the limiting exponential rate at every finite scaled vertical budget. Theorem 1 expresses the rate as a maximum over weights on roots of unity. Each cyclotomic orbit has a weight cap, and a quadratic constraint couples all the orbits.

For square slopes, Theorem 2 gives the rate immediately to the right of the previous endpoint $c_*$. With $a=A_{48}$ and $0<c-c_*\le (81+2\sqrt{33})/40000$, it is

$$
a-\frac{2(c-c_*)}{81+2\sqrt{33}}.
$$

The cyclotomic construction has denominator $93$ on this interval. The improved upper bound follows from the integer construction in Section 4. Matching it uses the concentration lemma in Section 5, including the argument for bounded-degree factors of arbitrary multiplicity.

## Reproduce the finite checks

Use a checkout of this branch with both sibling directories intact. From the directory containing this README, run

```sh
python -I -B verify_order48_right.py
```

Python 3.9 or newer suffices. The program uses the standard library and loads [verify_peaks.py](../006-polynomial-slopes/verify_peaks.py) and [verify_next_peak.py](../006-polynomial-slopes/verify_next_peak.py) directly. No package installation or network access is needed.

The program covers all 368 signed-square classes at orders 1 through 175 and checks the rational constants in the analytic bound for orders at least 176. It checks the gap below the maximizing peaks, both residual thresholds, and the matching costs in $\mathbb Q(\sqrt{33})$. Expected results include the four maximizing numerators $11,13,35,37$ at order 48, totals $29,48,16$ grouped by orbit size divided by the number of maxima, and the strict comparison $81+2\sqrt{33}<93$. All comparisons use exact arithmetic. The decimals at the end are illustrative.

The general limit and the bridge between the interval bounds and real phase products are written arguments. Neither the computations nor the AI reviews constitute formal verification or human peer review.

## Rebuild the paper

In this directory, with pdfLaTeX, Latin Modern, AMS-LaTeX, booktabs, geometry and hyperref installed, run

```sh
pdflatex -halt-on-error note.tex
pdflatex -halt-on-error note.tex
```
