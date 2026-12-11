# The sharp rectangle bound for tree-decompositions of the rook graph

**Xiang Qiu · 11 December 2026**

[English PDF](note.pdf) · [LaTeX source](note.tex) · [Finite search](search.py)

In every tree-decomposition of the $n$ by $n$ rook graph, one bag contains every cell in some choice of $\lceil n/3\rceil$ rows and $\lceil n/3\rceil$ columns. The bound is sharp for every positive integer $n$.

[Illingworth et al., *Iterated Treewidth*, Lemma 5.6 and Figure 4](https://arxiv.org/pdf/2612.04784v1#page=30) give a lower bound of $\lceil n/4\rceil$ and a three-part star attaining $\lceil n/3\rceil$. The note uses their bramble, their two cross rectangles and their star. The change is to group the components into two sets of weight at most $4n/3$ each.

## Verification and reproduction

- **Written proof.** A separate AI session checked the argument against the original paper. There has been no human expert review or formal verification.
- **Finite search.** The [script](search.py) scores every bag of each tested decomposition using integer arithmetic. It enumerates 2,515,371 assignments of row and column weights on selected trees and samples 54,400 further assignments. A second method checks the explicit cells in 908 cases. These tests cover selected models. The proof in the note gives the general bound. [Recorded output](search.out)

Run the following in this directory on Windows or Linux with Python 3.10 or later, using the standard library and enabled assertions. The script selects one available logical CPU.

```sh
python -B search.py
```

The recorded run ends with `total cases=2569771 hits=0 literal_checks=908` followed by elapsed time. The CPU number and duration can vary. The three-part star is checked for $3\le n\le20$, and five deliberately invalid decompositions test the verifier.

Run `pdflatex -no-shell-escape -halt-on-error note.tex` twice to rebuild the note. The [SHA-256 manifest](SHA256SUMS) covers the distributed files.

## Citation

Xiang Qiu, *The sharp rectangle bound for tree-decompositions of the rook graph*, BB6 Research note, 2026.
