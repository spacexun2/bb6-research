# 003 · A Valuation Proof of No Instantaneous Uniform Mixing on the 21-Cycle

Xiang Qiu · Research note · 29 November 2026

- [English short note (PDF)](note.pdf) · [LaTeX source](note.tex)
- [Valuation verifier](c21_valuation_certificate.py) · [All-real-time verifier](c21_all_real_certificate.py) · [Spectral exponents](phase_basis.py)

**Theorem.** Let $A$ be the adjacency matrix of the unweighted cycle $C_{21}$. For every real $t$, some entry of $e^{itA}$ has squared modulus different from $1/21$.

An earlier proof in the trureturing Lean project establishes the same theorem for $e^{-itA}$, which is equivalent by replacing $t$ with $-t$. It uses an integer Laurent identity to exclude common roots of ten Laurent polynomials in $(\mathbb C^\times)^6$. This note gives an independently derived route using valuations, exact finite enumeration, and Gelfond–Schneider. The Lean proof covers the theorem and its rational-time restriction. The priority of the valuation route remains open. [8 October 2026 source commit](https://github.com/the-omega-institute/trureturing/commit/2a86a344c02d8d9e83f18c134795bda0a319d723) · [Lean proof and theorem statement, lines 895–935](https://github.com/the-omega-institute/trureturing/blob/687878cf845802aba2692eeb304cb960d1306431/D5/S3/Quantum/Dynamics/CycleUniformMixing/CycleTwentyOneNoUniformMixing.lean#L895-L935)

## 1. The spectral equations

Set $\zeta=e^{2\pi i/21}$, $x=\zeta+\zeta^{-1}$, $\lambda_j=\zeta^j+\zeta^{-j}$, and $z_j=e^{it\lambda_j}$. Indices on $\lambda_j$ and $z_j$ are taken modulo $21$. Fourier diagonalization of the cycle gives $\lambda_j$ as the eigenvalues of $A$. A row of $e^{itA}$ is, up to a cyclic shift, the inverse discrete Fourier transform of $(z_j)$. The discrete Fourier transform of the squared moduli of that row is proportional to the circular autocorrelation of $(z_j)$. Uniform mixing therefore requires $\sum_{j=0}^{20}z_j/z_{j+s}=0$ for each nonzero shift $s$. Reflection $z_{-j}=z_j$ identifies the equations for $s$ and $-s$, so we use $1\le s\le10$. [Cao and Zhu, arXiv:2607.04207v1, Theorem 2.3](https://arxiv.org/html/2607.04207v1#S2.Thmtheorem3)

Define $D_0=2$, $D_1=x$, and $D_{j+1}=xD_j-D_{j-1}$, so $D_j(x)=\lambda_j$. The cyclotomic field $\mathbb Q(\zeta)$ has degree $\varphi(21)=12$ and is a quadratic extension of the real field $\mathbb Q(x)$, since $\zeta$ is non-real and satisfies $Z^2-xZ+1=0$ over $\mathbb Q(x)$. Thus $x$ has degree six. The roots of $1+\sum_{j=1}^{10}D_j$ are the ten distinct numbers $2\cos(2\pi j/21)$ for $1\le j\le10$. Removing the factors for primitive third and seventh roots gives the minimal polynomial

$$
x^6-x^5-6x^4+6x^3+8x^2-8x+1.
$$

Write $b_j\in\mathbb Z^6$ for the coefficients of the remainder of $D_j$ modulo that polynomial, ordered from constant to degree five. Put $X_k=e^{itx^k}$ for $0\le k\le5$, with $x^0=1$. For $m\in\mathbb Z^6$, write $X^m=\prod_{k=0}^5 X_k^{m_k}$. Then $z_j=X^{b_j}$, and the ten mixing equations are

$$
S_s(X)=\sum_{j=0}^{20}X^{b_j-b_{j+s}}=0,\qquad 1\le s\le10.
$$

The script [phase_basis.py](phase_basis.py) computes the exponents over the integers. Each sum uses all 21 starting positions on the ring.

## 2. Valuations and the finite search

Let $K=\mathbb Q(X_0,\ldots,X_5)$. If $u\in K$ is transcendental over $\mathbb Q$, include it in a transcendence basis and let $F$ be the field generated over $\mathbb Q$ by the other basis elements. The order of vanishing at $u=0$ on $F(u)$ extends to a discrete valuation $\nu$ on the finite separable extension $K/F(u)$, with $\nu(u)>0$ and $\nu$ trivial on $\mathbb Q^\times$. Such a valuation vanishes on every nonzero algebraic number in $K$. In the minimal polynomial of such a number, a positive or negative valuation would give a unique lowest term at the constant or leading term, respectively. [Stacks Project, Remark 15.113.6](https://stacks.math.columbia.edu/tag/0EXQ#remark-15.113.6)

Write $v_k=\nu(X_k)$ and $w_j=b_j\cdot v=\nu(z_j)$. A vanishing sum of nonzero terms must attain its minimum valuation at least twice. Let $\ell=\min_jw_j$ and $h=\max_jw_j$, with $\ell<h$. If a shift $s$ has exactly one ordered pair $(j,j+s)$ with $w_j=\ell$ and $w_{j+s}=h$, then $S_s$ has a unique term of weight $\ell-h$ and cannot vanish. This test counts pairs using all 21 vertices. A shift with zero such pairs leaves the assignment eligible for further checks.

We enumerate labels for $j=0,\ldots,10$, using $w_{-j}=w_j$. The three labels impose $w_j=\ell$, $\ell<w_j<h$, or $w_j=h$. Both extreme labels must occur. The scripts expand the labels to the full ring, apply the ordered-pair test, and eliminate the resulting linear equalities over $\mathbb Q$. They then substitute into the strict inequalities. A false constant inequality rules out its assignment. With one free variable, coincident or reversed strict bounds rule out its assignment. Any unresolved positive-dimensional case triggers a verifier failure.

### 2.1. If $X_0$ is algebraic, all $z_j$ are algebraic

Suppose the mixing equations hold, $X_0$ is algebraic, and some $z_j$ is transcendental. Apply the extension above with $u=z_j$. Since $v_0=0$ and $\lambda_0=2$, $\lambda_7=\lambda_{14}=-1$, the weights at $0,7,14$ are zero. They are interior weights because the spectrum sums to zero, so $\sum_jw_j=0$, and at least one weight is nonzero. Divide the weights by their positive maximum to set $h=1$ and write $\ell=-a$, $a>0$.

Only nine reflection representatives still need labels. The $3^9-2\cdot2^9+1=18{,}660$ assignments with both extremes reduce to $1{,}570$ under the ordered-pair test. The verifier excludes $1{,}442$ by inconsistent equalities and the remaining $128$ by a false constant strict inequality. This contradicts the existence of the valuation. It follows that every $z_j$ is algebraic. This also establishes the algebraicity step for nonzero rational multiples of $\pi$, where $X_0$ is a root of unity. [Verifier for $v_0=0$](c21_valuation_certificate.py)

### 2.2. The mixing equations force $X_0$ to be algebraic

If $X_0$ is transcendental, apply the extension with $u=X_0$, and divide by $\nu(X_0)>0$ to set $v_0=1$. Then $w_0=2$ and $w_7=-1$, so index $0$ has the interior or maximum label and index $7$ has the minimum or interior label. The remaining nine labels are initially unrestricted. Requiring both extremes gives $4\cdot3^9-4\cdot2^9+1=76{,}685$ assignments.

| Step | Count |
| --- | ---: |
| Assignments with both extremes | 76,685 |
| Survive the ordered-pair test | 13,371 |
| Rejected by inconsistent equalities | 12,021 |
| Rejected by a false constant strict inequality | 1,296 |
| Rejected by an empty strict interval for the sole free variable | 48 |
| Remaining full-rank assignments | 6 |

The remaining six weights each have at least two lowest terms in every original $S_s$. For each weight $v$, the table gives indices $i,j$ and a monomial shift $m$ for which the Laurent polynomial $S_i-X^mS_j$ has a unique lowest term of weight $-3$. The verifier subtracts the full polynomials, combines equal exponents, and checks the surviving terms at the minimum weight. Since $S_i(X)=S_j(X)=0$, the difference must vanish, contradicting the unique lowest term.

| $v$ | $(i,j)$ | $m$ | Unique lowest term |
| --- | --- | --- | --- |
| $(1,-1,1,-4,1,-15)$ | $(8,10)$ | $(5,-12,-5,7,1,-1)$ | $-X^{(7,-14,-9,8,2,-1)}$ |
| $(1,-1,1,-4,4,-13)$ | $(4,5)$ | $(2,-5,-4,5,1,-1)$ | $-X^{(0,-7,0,9,0,-2)}$ |
| $(1,-1,4,-2,14,-6)$ | $(2,8)$ | $(-5,9,2,-6,0,1)$ | $-X^{(-8,23,3,-17,0,3)}$ |
| $(1,0,4,-1,13,-6)$ | $(2,10)$ | $(0,-3,-3,1,1,0)$ | $X^{(4,0,-5,0,1,0)}$ |
| $(1,2,1,7,1,27)$ | $(1,5)$ | $(0,-4,0,5,0,-1)$ | $X^{(-2,-1,1,0,0,0)}$ |
| $(1,2,2,5,8,14)$ | $(1,4)$ | $(-2,1,4,0,-1,0)$ | $-X^{(-1,-8,7,6,-2,-1)}$ |

Thus $X_0$ must be algebraic. [Verifier for $v_0=1$](c21_all_real_certificate.py)

## 3. Excluding real times

At $t=0$, the transition matrix is the identity. At a hypothetical mixing time $t\ne0$, Sections 2.1–2.2 give algebraic numbers $e^{it}$ and $e^{it\lambda_3}$. Here $\lambda_3=2\cos(2\pi/7)$ satisfies $Y^3+Y^2-2Y-1=0$ by the seventh-root geometric sum. The polynomial has no rational roots, so $\lambda_3$ is algebraic irrational. By the exponential form of Gelfond–Schneider, for $y=it\ne0$, at least one of $\lambda_3$, $e^y$, and $e^{\lambda_3 y}$ is transcendental. This is a contradiction. [Godsil, Mullin, and Roy, arXiv:1301.5889v2, Theorem 3.3](https://arxiv.org/pdf/1301.5889v2#page=6)

## Reproduction and review

From this directory, use Python 3 with the standard library. Run with assertions enabled.

~~~sh
python -E -S -B c21_valuation_certificate.py
python -E -S -B c21_all_real_certificate.py
~~~

The first run should exclude all nonzero weights with $v_0=0$. The second should report six candidate weights and six contradictions. Pass the additional argument `--supports` to the second command to inspect the lowest terms in each original equation. These computations use integer arithmetic and exact rational linear elimination.

An independent AI reviewer checked the valuation extension and the final transcendence step, ran the all-real verifier under Python 3.12.10, and reproduced both enumerations with a separate spectrum calculation modulo the cyclotomic polynomial $\Phi_{21}$ and integer elimination. The reviewer also independently subtracted the full Laurent polynomials for each of the six witnesses. The review covered the valuation proof and its finite checks. Method priority remains unassessed by this review.

This note and its verification scripts were prepared with AI assistance.

## Build the PDF

In this directory, run `pdflatex -halt-on-error note.tex` twice with a standard LaTeX installation.
