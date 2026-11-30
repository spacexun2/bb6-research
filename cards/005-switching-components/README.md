# 005 · Minimum-mass switching components at minimum width

Xiang Qiu · Research note · Revision 1 · 29 November 2026

- **[Diderot preprint (OA:a651145f)](https://projectdiderot.com/papers/a651145f-4e35-46a0-969a-a7a68e3638bc)** · [English research note (PDF)](note.pdf) · [LaTeX source](note.tex)
- [Construction verifier](check_witnesses.py) · [Exact finite minima verifier](verify_small_minima.py)

Take two different integer images with the same line sums in the directions $(1,0),\ldots,(1,m-1)$. The bounding box of their nonzero difference has the minimum horizontal span $m$, corresponding to $m+1$ columns. Let $L_m(d)$ be the smallest sum of absolute differences between the images when the vertical span is at most $m(m-1)/2+d$.

If $d_m\log m/m\to c<\infty$, then $\log L_m(d_m)/m\to\lambda_c$. The exact rate is the unique $\lambda_c\in(0,\log 2]$ satisfying

$$
c=\sum_{q\ge1}\varphi(q)\left(\frac{\log 2}{q}-\lambda_c\right)_+.
$$

The minimum mass is subexponential in $m$ exactly when $d_m\log m/m\to\infty$. The proof constructs integer multipliers for the upper bounds and counts how many polynomial zeros each short arc requires for the matching lower bounds.

## Relation to previous work

Hajdu and Tijdeman give the integer switching-polynomial description. Ghiglione computes the mass of the bare product and proves a wider-box result for the same directions up to a shear. Theorem 3.7.2 gives binary witnesses of mass $O(m^4\log^4 m)$ in a square of side $O(m^2\log^2 m)$. Lester and Sørensen discuss the consecutive directions in Holub's sorted-projection question. The literature, public code, and formal libraries checked through 29 November 2026 did not yield the height-dependent rate at minimum horizontal span. [Switching polynomials](https://doi.org/10.1515/crll.2001.037) · [Ghiglione thesis, Theorem 3.7.2](https://d-nb.info/118325928X/34/#page=77) · [Sorted projections, §7](https://arxiv.org/html/2611.06470v4#S7)

## Revision history

**Revision 1 · 29 November 2026.** The background comparison now uses Ghiglione's binary bound in Theorem 3.7.2. The first posted version relied on the multiset count preceding (3.37) to support an $O(m^4)$ comparison. Distributing total multiplicity $r$ over $2r$ sites gives $\binom{3r-1}{r}$ distinct multisets. The displayed $\binom{2r^2}{r}$ counts choices among labeled copies and can count a single multiset several times. This counting step is outside the proof of the minimum-width theorem. [Thesis, p. 66](https://d-nb.info/118325928X/34/#page=78) · [First posted version](https://github.com/spacexun2/bb6-research/tree/325d4869b555bd8af7f0a79c5d2d3783db65b876/cards/005-switching-components)

## Reproduce the computations

From this directory, use Python 3.10 or later. Both scripts use the standard library.

~~~sh
python -I -B check_witnesses.py
python -I -B verify_small_minima.py
~~~

The first script checks the rectangular support and the vanishing of every required line sum for selected constructions. The three witnesses in the note have masses $186$, $5{,}556$, and $3{,}416{,}096$ for $m=12,24,48$. The second script exhaustively checks 27,900 multipliers across the 15 cases $2\le m\le6$ and $0\le d\le2$. For instance, it gives $(L_6(0),L_6(1),L_6(2))=(64,26,26)$. The exhaustive cutoff follows because the first and last columns of $P_m Q$ alone contribute $2\|Q\|_1$, and $Q=1$ gives mass $2^m$. The asymptotic results follow from the analytic proof.

An independent AI review reconstructed the key estimates, ran both scripts in isolation, and cross-checked the finite minima with a separate implementation.

To rebuild the note and its figure, run `pdflatex -halt-on-error note.tex` twice with a LaTeX installation that includes TikZ, Latin Modern, and booktabs.

## Citation

Cite the [Diderot preprint OA:a651145f](https://projectdiderot.com/papers/a651145f-4e35-46a0-969a-a7a68e3638bc). The manuscript and reproduction files for this version are available at [GitHub commit `08f5df6`](https://github.com/spacexun2/bb6-research/tree/08f5df6ca629fc56942ad3d4548b7d3e923dec0d/cards/005-switching-components).

```bibtex
@misc{qiu2026minimummass,
  author = {Qiu, Xiang},
  title = {Minimum-mass switching components at minimum width},
  year = {2026},
  howpublished = {Diderot preprint {OA:a651145f}},
  url = {https://projectdiderot.com/papers/a651145f-4e35-46a0-969a-a7a68e3638bc}
}
```
