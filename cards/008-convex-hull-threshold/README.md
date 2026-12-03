# Uniqueness at the threshold for a three-object convex hull

**Xiang Qiu · 3 December 2026**

[English PDF](note.pdf) · [LaTeX source](note.tex) · [Exact certificate](certificate.json)

Khandhawit's Theorem 2.7 gives the minimum area of the convex hull of a unit segment, an equilateral triangle of side $1/2$, and a rectangle of sides $a$ and $(1-a)/2$ at the threshold $a=a_c$. It leaves open whether the second angular minimizer can yield that area. The note excludes that angle pair and extends uniqueness of the minimizing placement up to Euclidean isometries to $a=a_c$. The minimum area and the known bounds for the worm problem stay the same. [Khandhawit, arXiv:2612.00211v1, §2.5](https://arxiv.org/html/2612.00211v1#S2.SS5)

## Verification and reproduction

- **Written proof.** A separate AI session reviewed the supporting-line argument, both geometric orientations, vertex coincidences, and all strict inequalities. The proof has received no human expert line-by-line review or formal verification.
- **Exact finite check.** The [certificate verifier](verify_certificate.py) verifies polynomial roots and isolates the relevant branch in rational intervals. It checks the angle equations and the strict support inequalities for both orientations. The geometric coverage is proved in the note.
- **Numerical cross-check.** The independent [translation search](numerical_check.py) gives best sampled areas of $0.2321192568$ for the diagonal control and $0.2364019883$ for the second pair. A Windows rerun reproduced every reported area to ten decimal places. The restart-spread diagnostic in one row varied from the recorded output. [Recorded output](numerical_check.out)

Run the checks with Python 3.10 or later, SymPy 1.14.0, and mpmath 1.3.0. Use assertions for the certificate.

```sh
python -B verify_certificate.py
python -B numerical_check.py
```

Run `pdflatex -no-shell-escape -halt-on-error note.tex` twice to rebuild the PDF. The [SHA-256 manifest](SHA256SUMS) records the distributed files.

## Citation

Xiang Qiu, *Uniqueness at the threshold for a three-object convex hull*, BB6 Research note, 2026.
