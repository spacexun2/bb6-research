# The finite-budget curve for minimum-mass switching components with polynomial slopes

**Xiang Qiu · 13 December 2026**

**[Diderot preprint (OA:2f61d30d)](https://projectdiderot.com/papers/2f61d30d-7ffe-4e3b-be64-f81a2a617d10)** · [English PDF](note.pdf) · [LaTeX source](note.tex) · [Exact square-slope checks](verify_order48_right.py) · [Earlier paper and companion scripts](../006-polynomial-slopes/)

For each fixed polynomial in the setting of the earlier paper, this paper gives the limiting exponential rate at every finite scaled vertical budget. Theorem 1 expresses the rate as a maximum over weights on roots of unity. Each cyclotomic orbit has a weight cap, and a quadratic constraint couples all the orbits.

Section 5 shows that the constant 2 in the concentration estimate is sharp, even for powers of quadratics. Section 7 gives a necessary and sufficient condition for the cyclotomic upper bound to be attained. In particular, orbits exactly at the target level can change the answer.

## Square slopes

Theorem 2 continues the earlier curve from the entry of order 48 down to rate $0.361$. Let $a=A_{48}$, $\Delta=a-A_9$, and $c_*=F_+(a)/2$. Set $\delta_0=\Delta/(1+2/\sqrt{33})$ and $\delta_1=\Delta/(1+1/(3\sqrt{2}))$. The rows give the excess budget $b(\delta)=2(c-c_*)$ as a function of the drop $\delta=a-\lambda_f(c)$ in the rate.

| Range | Excess budget $b(\delta)$ | Behavior |
| --- | --- | --- |
| $0\le\delta\le\delta_0$ | $(81+2\sqrt{33})\delta$ | The rate leaves the cyclotomic bound. |
| $\delta_0\le\delta\le\delta_1$ | $87\delta-6\Delta+\sqrt{39(4\delta^2+6(\Delta-\delta)^2)}$ | Order 9 contributes to the optimum. The curve is strictly convex. |
| $\delta_1\le\delta\le\Delta$ | $93\delta-(6-3\sqrt{2})(\Delta-\delta)$ | The weight cap at order 48 is attained. |
| $\Delta\le\delta\le a-0.361$ | $93\delta+6(\delta-\Delta)$ | The cyclotomic construction attains the optimum again. |

The first two joins have matching derivatives. At $\Delta$ the derivative of $b$ increases by $3\sqrt{2}$. Wherever differentiable, $dc/d\delta=b'(\delta)/2$ and $d\lambda_f/dc=-2/b'(\delta)$. In particular the initial rate slope is $-2/(81+2\sqrt{33})$.

## Reproduce the finite checks

Use a checkout of this repository with both sibling directories intact. From the directory containing this README, run

```sh
python -I -B verify_order48_right.py
```

Python 3.9 or newer suffices. The program uses the standard library and loads [verify_peaks.py](../006-polynomial-slopes/verify_peaks.py) and [verify_next_peak.py](../006-polynomial-slopes/verify_next_peak.py) directly. No package installation or network access is needed.

The verifier performs the following checks with integers and rational numbers.

- It bounds all orders $q\ge176$ by $0.36074$ and covers all 368 signed-square classes for $1\le q<176$. Outside the orders in the table of Section 8 all peaks are strictly below $0.361$.
- At order 9 the witness with numerator 1 and phase $622/1536$ gives the lower bound in $0.36743<A_9<0.36744$. All six roots attain the maximum. The four maximizing numerators at order 48 are $11,13,35,37$. Every nonmaximal peak at a listed order lies more than $0.015$ below that order's maximum.
- It checks the range bounds, the four cost formulas, the matching weights, the curvature numerator and the joins. The check uses polynomial identities by interpolation, as described in Appendix A. The cutoff $\lambda-h_*>0.361$ holds before the last endpoint. There $\lambda=0.361$ and $h_*=0$, so the excluded peaks are still strictly lower.
- The decimal slopes in the output are illustrative. A failed assertion or a nonzero exit code indicates that verification did not complete.

The general limit and the bridge between the interval bounds and real phase products are written arguments. Neither the computations nor the AI reviews constitute formal verification or human peer review.

## Rebuild the paper

In this directory, with pdfLaTeX, Latin Modern, AMS-LaTeX, booktabs, geometry and hyperref installed, run

```sh
pdflatex -halt-on-error note.tex
pdflatex -halt-on-error note.tex
```

## Citation

Cite the [Diderot preprint OA:2f61d30d](https://projectdiderot.com/papers/2f61d30d-7ffe-4e3b-be64-f81a2a617d10). The manuscript and reproduction files for this version are available at [GitHub commit `ce211af`](https://github.com/spacexun2/bb6-research/tree/ce211affafc19a4c96731442e22052890e79ef63/cards/010-finite-budget-curve).

```bibtex
@misc{qiu2026finitebudget,
  author = {Qiu, Xiang},
  title = {The finite-budget curve for minimum-mass switching components with polynomial slopes},
  year = {2026},
  howpublished = {Diderot preprint {OA:2f61d30d}},
  url = {https://projectdiderot.com/papers/2f61d30d-7ffe-4e3b-be64-f81a2a617d10}
}
```
