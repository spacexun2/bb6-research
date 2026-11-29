# Conjugate constraints on minimum-mass switching components

**BB6 Research Note 006 · Xiang Qiu · 30 November 2026**

[English PDF](note.pdf) · [LaTeX source](note.tex) · [Finite array verifier](verify_witnesses.py) · [Square-period certificate](verify_peaks.py) · [Independent peak check](crosscheck_peaks.py)

Fix the horizontal span at the smallest value that permits two integer multisets to have identical projections. This note asks how increasing the available height changes the least nonzero mass of the difference. For directions \((1,f(j))\) from a fixed integer polynomial of degree at least two, the note gives upper and lower bounds on the exponential rate, an exact small-budget regime, and a necessary and sufficient condition for subexponential mass. For square slopes, it proves that treating individual roots of unity independently underestimates the rate throughout a range of budgets.

## A two-piece exact rate for square slopes

Let \(m\) be the number of directions, \(d_m\) the extra vertical span, and \(c=\lim d_m\log m/m\). The rate in Theorem 2 is exact on an interval whose endpoints are approximately \(0.6525\) and \(0.7731\). It is affine with slope \(-2/27\) until the twelfth cyclotomic orbit begins to contribute just above \(c_\ast\approx0.67515\). At the breakpoint the rate is exactly \(\log(64(2+\sqrt3))/12\). The slope from there to the upper endpoint is \(-2/31\). The theorem specifies the exact constants and covers both endpoints and the breakpoint. The complete finite-budget curve for square slopes is open in this note.

The proof uses a resultant bound adapted from the proof of Theorem 7 in Niedbala Giraudin's preprint. For the square-slope interval, a quadratic Gauss-sum estimate excludes all orders \(q\ge128\). An integer and rational arithmetic certificate covers every phase for the remaining 127 orders. [Preprint, Section 3.1](https://arxiv.org/html/2610.00386v3#S3.SS1)

## Reproduce

Run from this directory with Python 3.9 or later. All three scripts use only the standard library. Assertions must be enabled.

```sh
python -I -B verify_witnesses.py
python -I -B verify_peaks.py
python -I -B crosscheck_peaks.py
```

The witness script checks the comparison of the two fifth-order peak heights and verifies finite integer arrays against their prescribed spans and line sums. The square-period certificate checks 254 phase classes, certifies the eight relevant orders, and prints rational enclosures for the two endpoint budgets and the breakpoint. Its comparisons use exact integers and fractions. The decimals in its output summarize those comparisons.

The independent script checks all 4,958 primitive numerators below order 128, reusing identical or reflected residue multisets. It brackets the unique maximum between each pair of consecutive zeros and separately confirms the thresholds. It does not read the other scripts.

To rebuild the PDF, run `pdflatex -halt-on-error note.tex` twice with a TeX Live installation that includes Latin Modern, AMS-LaTeX, booktabs, geometry, and hyperref.

## Closest prior results

- Hajdu and Tijdeman characterize the integer kernel of the line sums. At minimum horizontal span their result reduces the problem to a one-variable integer multiplier. [Theorem 1](https://math.unideb.hu/sites/default/files/inline-files/disctom8.pdf#page=4)
- Note 005 determines the exact rate for consecutive linear slopes, where all primitive roots of one order have the same peak height. [Fixed revision of Note 005](https://github.com/spacexun2/bb6-research/tree/5c9a8c6807c04a058df12175207cecfd84177aa9/cards/005-switching-components)
- Pritsker obtains integer extremal polynomials on common lemniscate levels. The square-slope problem uses different peak heights within a cyclotomic orbit. [Theorem 1.4](https://arxiv.org/pdf/math/0101166v1#page=5)
- Bell, Borwein, and Richmond prove exponential lower bounds for unweighted products associated with quadratic sequences. Here the minimization includes an integer multiplier with a given degree budget. [Theorems 2.6–2.7](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8625.pdf#page=13)

Codex assisted with the derivation, computation, and preparation of this research note. The proofs and the exact certificate were checked by separate AI reviewers.
