# 004 · Random Flip Distances on Four-Row Domino Boards

Xiang Qiu · Research note · 29 November 2026

- [English short note (PDF)](note.pdf) · [LaTeX source with both figures](note.tex)
- [Flip-graph breadth-first search](flip_bfs.py) · [Exact moment verifier](verify_moments.py)

Choose two domino tilings of an open $4\times n$ rectangle independently and uniformly. Let $D_n$ be the minimum number of flips between them. The mean and variance are $\mu n+O(1)$ and $\sigma^2n+O(1)$. Writing $r$ for the largest real root of $x^4-x^3-5x^2-x+1$, the coefficients are

$$
\begin{aligned}
\mu &= \frac{2(46r^3-46r^2-276r+473)}{725}
      =1.026596439823190\ldots,\\
\sigma^2 &= \frac{2(505351938r^3-900604840r^2-1626154850r+482780317)}
                  {320105625}
      =1.120067603069141\ldots>0.
\end{aligned}
$$

The proof starts from the height-distance formula and weights pairs of column states to obtain the entire ordered distance distribution for every length. One figure illustrates the flip distance between two tilings of equal height rank. A second figure shows that cross-cut covariances contribute approximately $0.22419$ to the variance coefficient.

## Prior work

The paper gives the source and scope of the known height-distance formula, generic partial-cube moment formulas, the width-two distance distribution, and the width-four single-tiling transfer. It also compares recent rectangular rank calculations, a fixed toroidal distance computation, and a Lean result for tiling counts. Within the public literature, code, and formal libraries checked through 29 November 2026, we found no evaluated formulas for the two coefficients above in the open width-four model. [Height distances](https://doi.org/10.1007/BF02570703) · [Width-two distribution](https://users.fmf.uni-lj.si/klavzar/preprints/FibonacciWiener-revised.pdf) · [Width-four single-tiling transfer](https://faculty.uml.edu/jpropp/491/A10.pdf)

## Reproduce the computations

Run from this directory with Python 3.10 or later.

~~~sh
python -B flip_bfs.py 6
uv run --with sympy==1.14.0 python -B verify_moments.py
~~~

The BFS uses only the standard library. The exact verifier uses SymPy 1.14.0, compares all distance frequencies on 89,429 ordered pairs for $n=1,\ldots,6$, and evaluates the two coefficients by algebraic linear solving. A separate AI review reconstructed the cut distances and used characteristic-polynomial derivatives to obtain the same coefficients.

To rebuild the note and figures from source, run `pdflatex -halt-on-error note.tex` twice with a LaTeX installation that includes TikZ, Latin Modern and booktabs.
