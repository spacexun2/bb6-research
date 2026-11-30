# A lower bound for even exact-distance domination in grid graphs

**Xiang Qiu · 30 November 2026**

[English PDF](note.pdf) · [LaTeX source](note.tex) · [Exact verifier](check_local_overlap.py)

Each selected vertex covers itself and the vertices at Manhattan distance exactly $k$. For every even integer $k\ge4$ and all positive integers $m,n$, Theorem 1 shows that covering the $m\times n$ grid requires at least $\lceil mn/(4k-1)\rceil$ selected vertices.

## Relation to earlier bounds

Theorem 3.11 of Das, Das, and Sadhukhan gives a square-grid density lower bound of $1/(4k)$ for even $k\ge4$. Their Remark 5.1 gives the corresponding rectangular lower bound $\lceil mn/(4k)\rceil$. [Exact-Distance Domination in Grid Graphs, arXiv:2607.29648v2](https://arxiv.org/html/2607.29648v2)

Talia's preprint of 26 November 2026 gives the exact density $\delta_4=3/43$ in item 1 and the stronger lower bound $\delta_k\ge2/(7k)$ for all even $k\ge6$ in item 6. Both results give corresponding lower bounds for all finite rectangles. Together they give stronger bounds throughout the range of Theorem 1. The proofs are in the ZIP embedded in the preprint PDF, under `grid_exact_distance4/exact.md` and `grid_even_general/track.md`. [Talia, Diderot preprint OA:58ab5b01 v1](https://projectdiderot.com/papers/58ab5b01-3732-488b-ba22-287d8af9418f)

This note collects a short proof of the weaker bound $1/(4k-1)$. Lemma 2 shows that covering the eight distance-two neighbours of a selected centre forces four distinct points on its shell to lie on other centres' shells. Counting over one period gives the finite-rectangle bound.

## Verification and reproduction

- **Written proof.** A separate AI reviewer checked the full argument for every even $k\ge4$, including the smallest radius, the case where a selected vertex covers itself, and the period count for odd grid dimensions. The PDF contains that argument.
- **Exact finite check.** The Python verifier exhausts the local configurations in the original Manhattan coordinates for $k=4,6,\ldots,24$. In all 11 cases it rules out covering the eight distance-two target points with at most three shared shell points. It also checks a local witness with exactly four shared points.

Run from this directory with Python 3.10 or later. The script uses only the standard library and requires assertions to be enabled.

~~~sh
python -I -S -B check_local_overlap.py
~~~

To rebuild the PDF, run `pdflatex -halt-on-error note.tex` twice with a TeX Live installation that includes Latin Modern, AMS-LaTeX, geometry, xcolor, and hyperref.

AI tools assisted with literature search, derivation, checking, and preparation of the note.
