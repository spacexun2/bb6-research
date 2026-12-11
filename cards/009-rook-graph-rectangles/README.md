# The sharp rectangle bound for tree-decompositions of the rook graph

**Xiang Qiu · 11 December 2026**

[English PDF](note.pdf) · [LaTeX source](note.tex) · [Finite search](search.py)

For integers $r,c\ge1$, every tree-decomposition of the $m$ by $n$ rook graph has a bag containing an $(r+1)$ by $(c+1)$ coordinate rectangle exactly when $m>2r$, $n>2c$ and either $m>3r$ or $n>3c$. For $m\le n$, the largest guaranteed square side is $\min\{\lceil m/2\rceil,\lceil n/3\rceil\}$.

For $s=\min(m,n)$ and $Q=3/\sqrt 2$, starred iterated treewidth is at least

$$
\max\{2\lceil\log_6 s\rceil,\ 1+\lceil\log_Q((Q-2)s)\rceil\}.
$$

On a square board, choosing one coordinate rectangle per round guarantees $\log_Q s+O(1)$ rounds, with a matching upper bound for this restricted strategy. The exact starred iterated treewidth values for square boards of orders one through six are 0, 2, 3, 3, 3 and 4.

[Illingworth et al., *Iterated Treewidth*, Lemma 5.6 and Figure 4](https://arxiv.org/pdf/2612.04784v1#page=30) give a lower bound of $\lceil n/4\rceil$ on the square board and a three-part star attaining $\lceil n/3\rceil$. This note adapts their bramble and cross rectangles by counting rows alone. The constructions use their path decomposition from Lemma 5.4 and their star, both adapted to rectangular boards.

## Verification and reproduction

- **Written proof.** A separate AI session checked the argument against the original paper. There has been no human expert review or formal verification.
- **Small-board upper bounds.** The [verifier](upper_verify.py) reads the [recursive decompositions](upper.json) and checks the trees, the bags and the terminal cliques directly. The [generator](upper.py) rebuilds the certificate with a single LF at the end. [Verification output](upper.out)
- **Six-by-six lower bound.** The [partition checker](six_check.py) tests the two inner graphs in the proof on all 70,455 eligible partitions of twelve vertices and all 75 of six. It also checks a two-part forest control. [Partition output](six_check.out)
- **Rectangular boards.** The [rectangle checker](check_rectangles.py) minimizes the maximum available width separately for each height, using dynamic programming over sets of eliminated cells on 19 small boards. It also checks all bags of 243 explicit path and star decompositions. [Recorded output](check_rectangles.out)
- **Finite search.** The [script](search.py) scores every bag of each tested decomposition using integer arithmetic. It enumerates 2,515,371 assignments of row and column weights on selected trees and samples 54,400 further assignments. A second method checks the explicit cells in 908 cases. These tests cover selected models. The proof in the note gives the general bound. [Recorded output](search.out)

Run the following in this directory with Python 3.10 or later and the standard library. The first two commands check Proposition 2. To regenerate the certificate, run `python -I -B upper.py` before verification. The final two commands reproduce the earlier finite checks.

```sh
python -I -B upper_verify.py
python -I -B six_check.py
python -B search.py
python -B check_rectangles.py
```

The recorded run ends with `total cases=2569771 hits=0 literal_checks=908` followed by elapsed time. The CPU number and duration can vary. The three-part star is checked for $3\le n\le20$, and five deliberately invalid decompositions test the verifier.

Run `pdflatex -no-shell-escape -halt-on-error note.tex` twice to rebuild the note. The [SHA-256 manifest](SHA256SUMS) covers the distributed files.

## Citation

Xiang Qiu, *The sharp rectangle bound for tree-decompositions of the rook graph*, BB6 Research note, v1.2, 2026.
