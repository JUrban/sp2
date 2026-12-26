# Direct polynomial certificates

The main computational witnesses in this folder need only scalar spherical harmonics and [the radial argument](radial.md). The representation graph explains the choice of polynomials. One can treat its equations simply as a recipe for real polynomials, with the direct checks below establishing all required properties. In particular these bounds can be used without proving the matrix-valued recurrences or the representation-theoretic input.

## Recipe

Take a representative dimension $N$. The CSV gives $k$, $s$, and a list of triples $(j,a,b)$ encoding all vertices $(i,j)$ with $a\le i\le b$. In [kernels.py](kernels.py) compute the positive graph weights by solving the indicated linear system and eliminate the second row to get coefficients $\alpha_i(t)$. This uses the rational formulas in [verify.py](../lead/paths/verify.py). The pivot and positivity checks prove that the weights exist.

Let $G_j^{(m)}$ denote the Gegenbauer polynomial in dimension $m$ normalized at $1$. Write $\alpha_i(t)=\sum_q a_{iq}t^q$. Start with
$$
 B_{k+1,q}=0,\qquad
 B_{k,q}(t)=\sum_i a_{iq}G_{i-k}^{(N+2k)}(t).
$$
For $k\ge r\ge1$ put $\lambda=(k-r)(k+r+N-3)$, $m=N+2r$ and define
$$
 B_{r-1,q}=
 \frac{\lambda B_{r+1,q}+(m-4)(t B_{r,q}-(1-t^2) B'_{r,q})}{\lambda+m-4}.
$$
Finally set $W_r=\sum_q t^q B_{r,q}$. These steps are in [full.py](full.py). Equation (2) of [the angular derivation](kernels.md) motivates grouping by the index $q$, since the downward recurrence has no dependence on $i$.

Choose a polynomial $Q_r$ separately for each $r$ and form
$$
 p(t)=\sum_{r=0}^k h_r(N-2)\, W_r(t)^2\,Q_r(t),\qquad F(t)=(t-s)p(t).
$$
This extends [a06's multiplier method](../a06/README.md) to multiple squares. The graph provides useful starting weights. Independent multipliers shift the relative contributions of the squares to the value at 1 and the spherical mean.

* [modal.py](modal.py) reads $Q_k,\ldots,Q_0$ in that order, separated by vertical bars, each in increasing monomial order.
* [batch.py](batch.py) uses a common formula evaluated at $x=r(r+N-4)/(k(k+N-4))$. For the array $c$ from [coefficients.py](coefficients.py) the multiplier is
$$
 Q_r(t)=\sum_{i,j} x^i(c_{i,2j}+t c_{i,2j+1})(1-t^2)^j.
$$
This smaller parameterization uses the eigenvalues of the spherical Laplacian in the common orthogonal complement. Every coefficient in these formulas is interpreted using its decimal string.

## Checks

1. Each $Q_r$ is strictly positive on $[-1,1]$. On each piece of an adaptive dyadic partition, map $[-1,1]$ affinely to that piece. The resulting polynomial's constant coefficient exceeds the sum of absolute values of its other coefficients. Thus $p\ge0$. Check $p(1),p(s)>0$ as well.
2. Write $F=\sum_\ell [F]_\ell h_\ell(N)G_\ell^{(N)}$. For $F=\sum_j f_j t^j$ use
$$
 [F]_\ell=\sum_{q\ge0}\frac{f_{\ell+2q}(\ell+2q)!}{2^{\ell+2q}q!(N/2)_{\ell+q}}.
$$
Here $(z)_k$ is a rising factorial. This follows by integrating the monomials against $G_\ell^{(N)}$ via Rodrigues' formula and a beta integral. Equivalently it follows by induction from the recurrence $[tF]_\ell=(\ell[F]_{\ell-1}+(N+\ell-2)[F]_{\ell+1})/(N+2\ell-2)$ starting at $F=1$. The implementation obtains the reciprocal factorial factors as coefficients of successive derivatives of $\sum_j t^j/(j!(N/2)_j)$ truncated at $\deg F$. Check $[F]_\ell>0$ through the full degree. The addition formula gives positive definiteness on $S^{N-1}$.
3. For each dimension $n$ in the row, where $n\le N$, restrict to an equatorial $S^{n-1}$. This preserves positive definiteness. Recompute both $M_p$ and $F_0$ in dimension $n$ by the even-moment recurrence $m_0=1$, $m_{j+2}/m_j=(j+1)/(n+j)$, with odd moments zero. For singleton rows $n=N$ use $F_0=[F]_0$ directly. Check positive values. Recheck all [radial inequalities](radial.md) in dimension $n$, including the two endpoints of the convex test. The singleton table uses $T=12$, Taylor order 32, the grouped table $T=14$, order 36. Grouped upper bounds are printed in descending dimension order starting at $N$.
4. Every output decimal is strictly greater than the corresponding upper enclosure from the formula. Neither solver accuracy nor optimality of the weights, angle, degree or cutoff is assumed. The numerical support and multiplier searches are outside the verifier.
