# A lower bound for even exact-distance domination in grid graphs

**Xiang Qiu · 30 November 2026**

[English PDF](note.pdf) · [LaTeX source](note.tex) · [Exact verifier](check_local_overlap.py)

Each selected vertex covers itself and the vertices at Manhattan distance exactly $k$. For every even integer $k\ge4$ and all positive integers $m,n$, Theorem 1 shows that covering the $m\times n$ grid requires at least $\lceil mn/(4k-1)\rceil$ selected vertices.

## Which bound improves

Theorem 3.11 of Das, Das, and Sadhukhan gives a square-grid density lower bound of $1/(4k)$ for even $k\ge4$. Their Remark 5.1 gives the corresponding rectangular lower bound $\lceil mn/(4k)\rceil$. The new density lower bound is $1/(4k-1)$. For $k=4$, it rises from $1/16$ to $1/15$. Their construction gives the upper bound $3/43$, and the exact density remains open. [Exact-Distance Domination in Grid Graphs, arXiv:2607.29648v2](https://arxiv.org/html/2607.29648v2)

Lemma 2 proves that in a covering of the infinite lattice, the distance shell of every selected centre has at least four distinct points shared with other centres' shells. A count over one period transfers the resulting lower bound to every finite rectangle.

## Verification and reproduction

- **Written proof.** A separate AI reviewer checked the full argument for every even $k\ge4$, including the smallest radius, the case where a selected vertex covers itself, and the period count for odd grid dimensions. The PDF contains that argument.
- **Exact finite check.** The Python verifier exhausts the local configurations in the original Manhattan coordinates for $k=4,6,\ldots,24$. In all 11 cases it rules out covering the eight distance-two target points with at most three shared shell points. It also checks a local witness with exactly four shared points.

Run from this directory with Python 3.10 or later. The script uses only the standard library and requires assertions to be enabled.

~~~sh
python -I -S -B check_local_overlap.py
~~~

To rebuild the PDF, run `pdflatex -halt-on-error note.tex` twice with a TeX Live installation that includes Latin Modern, AMS-LaTeX, booktabs, geometry, xcolor, and hyperref.

AI tools assisted with literature search, derivation, checking, and preparation of the note.
