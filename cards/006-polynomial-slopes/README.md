# Conjugate constraints on minimum-mass switching components

**Xiang Qiu · 30 November 2026**

**[Diderot preprint (OA:71e3deee)](https://projectdiderot.com/papers/71e3deee-12cc-4f89-9de8-c00f56fe4080)** · [English PDF](note.pdf) · [LaTeX source](note.tex) · [Finite array verifier](verify_witnesses.py) · [Square-period certificate](verify_next_peak.py) · [Independent peak check](crosscheck_next_peak.py) · [Lean certificate for order 48](lean/Order48.lean)

Fix the horizontal span at the smallest value that permits two integer multisets to have identical projections. This note asks how increasing the available height changes the least nonzero mass of the difference. For directions \((1,f(j))\) from a fixed integer polynomial of degree at least two, the note gives upper and lower bounds on the exponential rate, an exact small-budget regime, and a necessary and sufficient condition for subexponential mass. For square slopes, it proves that treating individual roots of unity independently underestimates the rate throughout a range of budgets.

## An exact rate interval for square slopes

Let \(m\) be the number of directions, \(d_m\) the extra vertical span, and \(c=\lim d_m\log m/m\). Theorem 2 gives the exact rate from \(c\approx0.652474\) to \(c_*\approx2.8911291047\), including both endpoints. The rate is affine on seven pieces. The breakpoints occur as orders 12, 13, 24, 20, 11, and 15 begin to contribute. At the first breakpoint the rate is exactly \(\log(64(2+\sqrt3))/12\).

The proof uses a resultant bound adapted from the proof of Theorem 7 in Niedbala Giraudin's preprint. Among the orders that contribute, at least half of the primitive roots attain the peak for their order. Order 48 first violates this condition as the budget increases. Its peak is attained by four of sixteen primitive roots, and its contribution is zero at \(c_*\). Whether the formula remains exact beyond \(c_*\) is open here. [Preprint, Section 3.1](https://arxiv.org/html/2610.00386v3#S3.SS1)

**Update.** [Note 010](../010-finite-budget-curve/) answers this question by showing that the cyclotomic formula gives a strict upper bound just beyond \(c_*\) and becomes exact again when the rate reaches \(A_9\).

## Reproduce

Run from this directory with Python 3.9 or later. The scripts use only the standard library. Assertions must be enabled.

```sh
python -I -B verify_witnesses.py
python -I -B verify_peaks.py
python -I -B verify_next_peak.py
python -I -B crosscheck_next_peak.py
```

The witness script checks the two fifth-order peak heights and verifies finite arrays against their prescribed spans and line sums. The extended certificate reuses the rational interval routines in the earlier peak script. It covers the whole circle in 368 phase classes for orders 1 through 175 and checks the constants in the analytic bound for every order at least 176.

The independent script checks 9,370 primitive numerators up to order 175. It brackets the unique maximum between each pair of consecutive zero phases. It independently certifies \(2.891129104679765<c_*<2.891129104770867\).

To rebuild the PDF, run `pdflatex -halt-on-error note.tex` twice with a TeX Live installation that includes Latin Modern, AMS-LaTeX, booktabs, geometry, and hyperref.

### Lean 4 check for order 48

The Lean kernel checks the four signed-square classes and residue count totals, the rational comparisons for the bounding constants, the interval-product comparisons, and the lower witness for the winning class. It also proves the dyadic coverage argument under the midpoint splitting property.

Section 6.2 supplies the written analysis that relates the integer comparisons to the real period product. Together they bound the three losing peaks above by \(0.326\) and the winning peak between \(0.36898\) and \(0.36899\). The all-order classification and the exact mass rate also use the Python certificates and the written proofs.

Run from the directory containing this README with [elan](https://github.com/leanprover/elan) installed. The toolchain file pins Lean 4.34.0, and the certificate uses only the Lean standard library.

~~~sh
cd lean
lean Order48.lean
~~~

The axiom audit printed by the file reports no dependencies for the finite arithmetic theorems and only `propext` and `Quot.sound` for the coverage lemmas.

## Closest prior results

- Hajdu and Tijdeman characterize the integer kernel of the line sums. At minimum horizontal span their result reduces the problem to a one-variable integer multiplier. [Theorem 1](https://math.unideb.hu/sites/default/files/inline-files/disctom8.pdf#page=4)
- Xiang Qiu determines the exact rate for consecutive linear slopes, where all primitive roots of one order have the same peak height. [Minimum-mass switching components at minimum width, Diderot OA:a651145f](https://projectdiderot.com/papers/a651145f-4e35-46a0-969a-a7a68e3638bc)
- Pritsker obtains integer extremal polynomials on common lemniscate levels. The square-slope problem uses different peak heights within a cyclotomic orbit. [Theorem 1.4](https://arxiv.org/pdf/math/0101166v1#page=5)
- Bell, Borwein, and Richmond prove exponential lower bounds for unweighted products associated with quadratic sequences. Here the minimization includes an integer multiplier with a given degree budget. [Theorems 2.6–2.7](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8625.pdf#page=13)

Codex assisted with the derivation, computation, and preparation of this research note. Separate AI reviewers checked the proofs and the exact certificates.

## Citation

Cite the [Diderot preprint OA:71e3deee](https://projectdiderot.com/papers/71e3deee-12cc-4f89-9de8-c00f56fe4080). The manuscript and reproduction files for the Diderot version are available at [GitHub commit `952f52f`](https://github.com/spacexun2/bb6-research/tree/952f52fce2d00ed5d3a8c7d81371a65bb260e0d7/cards/006-polynomial-slopes). The [current GitHub PDF](note.pdf) cites the linear-slope result via its Diderot record.

```bibtex
@misc{qiu2026conjugate,
  author = {Qiu, Xiang},
  title = {Conjugate constraints on minimum-mass switching components},
  year = {2026},
  howpublished = {Diderot preprint {OA:71e3deee}},
  url = {https://projectdiderot.com/papers/71e3deee-12cc-4f89-9de8-c00f56fe4080}
}
```
