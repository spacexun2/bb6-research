# 001 · Maximum Transients in Rule 90 Rings with Two Rule 150 Sites

Xiang Qiu · [Version 1.1.0](https://github.com/spacexun2/bb6-research/releases/tag/001-v1.1.0)

We consider ring lengths $n\geq 3$. For even $n$ with two Rule 150 sites at shorter distance $d$, the maximum transient is the smaller of $\mathrm{lowbit}(d)-1$ and $\mathrm{lowbit}(n)/2$. Here $\mathrm{lowbit}(m)$ is the largest power of two dividing $m$. The smallest even counterexample to using the distance term alone is $n=10,d=4$, where the maximum transient is $1$.

If the maximum transient $h$ is positive, a uniformly chosen initial state on such an even ring takes exactly $h$ steps to reach a cycle with probability $3/4$.

The note gives a direct proof, treats odd rings and the single-site case, and explains how Cattell's cyclic parity theorem also yields the even-ring formula. It is a research note with attribution to the prior literature.

- [English note (PDF)](note.pdf) · [LaTeX source](note.tex)
- [Experiment](experiment.py) · [Reference output](results.csv)

## Reproduce the computations

From this directory, run with Python 3.10 or later. The script uses only the standard library. Run without Python's optimization flag so its assertions are active.

```sh
python experiment.py --output reproduced.csv
python -c "from pathlib import Path; assert Path('reproduced.csv').read_bytes().splitlines() == Path('results.csv').read_bytes().splitlines()"
```

The reference run checks 20,972 configurations using exact arithmetic over GF(2). It also checks 4,366 by independent rank iteration and 32 by direct enumeration of all initial states. The note explains the differences between these checks and gives the scanned ranges.

To build the note from source, run `pdflatex -halt-on-error note.tex` twice with a standard LaTeX installation.
