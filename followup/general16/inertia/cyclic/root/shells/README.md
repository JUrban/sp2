# Can an extra factor at the centre rule out the seven-shell distribution?

**No for the entire local comparison below.** This includes arbitrary finite collections of positive angular kernels with unbounded degrees, and arbitrary real radial products on the short range. All squared cutoffs are strict. In particular the [idea of weighting the centre](../plan.md) by a positive sum of displacements cannot reject the [older seven-shell pair](../../../../uniqueness/cyclic/README.md) at the natural cutoff $3.2$. The new certificate even has zero radial variance, as if every centre had exactly the same neighbour counts.

## Statement

Set $r_0=0$, $m_0=1$, and use the following seven lengths $r_i$ (actual distances). Use any **one** common value $1\le \theta\le 5/4$ in the masses. At $\theta=1$ the table gives the old pair below $3.2$.

| $25r_i$ | $10^6 m_i/\theta$ |
|---:|---:|
|50|4846075443|
|63|101465919070|
|64|17636148222|
|72|174008571218|
|73|507764649901|
|78|506974892554|
|79|522312000081|

Consider a symmetric real function $H(r,s)$ supported in $0\le r,s<3.2$. Suppose $L(x,y)$ vanishes unless both norms are below $3.2$ and is a positive semidefinite kernel on the origin and the seven spheres, continuous on this union. Suppose for all triangles with side lengths zero, in our list, or at least $3.2$, including coincidences,

$$
 \sum_{\text{three roots}} L(x,y)
 \ \le\
 \sum_{\text{three roots}} H(|x|,|y|).
$$

Here $x,y$ denote the two vectors from the chosen root. We may take $L$ symmetric and real. Then

$$
 \boxed{\quad \sum_{i,k=0}^7 m_i m_k H(r_i,r_k)\ge 0.\quad}
$$

For instance take $H=(p\otimes b+b\otimes p)/2$. If the proposed multiplier $p$ has positive sum on the table, the sum of $b$ must be nonnegative. This is precisely where a separation by the local weighted argument would need a negative answer. The statement even allows arbitrary choices of $p,b$ outside the listed arguments as long as the support condition holds. It does not cover the [full Gaussian kernel](../pattern.pdf), constraints using the number of common neighbours at a far edge, inequalities involving a fourth point, or integrality of actual counts.

## Proof

Use nonnegative formal counts of **ordered triples** with exchangeable labels. At a root, record the two incident lengths $r_i,r_k$ and the opposite length $t$. We give the following local table.

* If all coincide give weight one. If exactly two coincide and the nonzero length is $r_i$, give weight $m_i$ for each of the three positions of the singleton.
* For distinct sites with three listed lengths give the same weight $Q_{ikl}$ for every position of the three indices. With exactly two short sides, give the specified weight for their two indices and the long side in any position. Each ordered list of lengths occurs only once, including when lengths repeat.
* Average all directions uniformly over rotations and reflections. For two positive short incident lengths write $T_{ik}$ for the measure of the cosine of their angle, including the coincidence at cosine one. It includes all listed opposite lengths and all chosen long chords.

The table satisfies
$$
 T_{ik}([-1,1])=m_i m_k,\qquad
 \left(\int Z_j(t)\,dT_{ik}(t)\right)_{1\le i,k\le7}
 \succeq 0\quad(j\ge1)
$$
with $Z_j=C_j^7/C_j^7(1)$. Thus the mean of $H$ at a fixed root is the displayed quadratic form. The mean here is an unnormalized sum. The corresponding mean of $L$ is nonnegative. Indeed, first use a single square $L(x,y)=f(x)f(y)$. On each sphere expand $f$ in the same orthonormal harmonic basis for uniform probability. At fixed cosine, averaging over the second direction multiplies each harmonic of degree $j$ by $Z_j$, as in [Lemma 3 of the diagonal paper](../../diagonal.pdf). The degree-zero contribution is the square of the weighted sum of the eight means including the value at zero. Every other contribution is nonnegative by the matrices. This expansion is valid by contraction in $L^2$. For a general continuous positive kernel, represent it by inner products of vectors with kernel inner product and approximate their compact image uniformly by finite-dimensional projections. The sum of squares argument passes to the limit. The cyclic triangle inequality now proves the statement because the table assigns the same mass and rotation law after rerooting.

### Checking the numbers

Run the following command here with Python 3.10 or later. No third-party packages are used.

```sh
python -ISB check.py
```

The checker reads [756 integers](coefficients.txt). Write $w_i$ for the second column, $d=800000$ and $p=10^{13}$. First use the largest masses $M_i=w_i/d$. All weights below are in units $1/(pd^2)$.

1. For the 84 triples $1\le i\le k\le l\le7$ in lexicographic order, the input integer times $w_iw_k$ is the weight of the triple in each ordering.
2. For each of the 28 pairs $i\le k$ in lexicographic order use 24 equally spaced cosines from that for chord $3.2$ down to $-4/5$, inclusive. Multiply the next 24 integers by $w_iw_k$. Adjust the entry corresponding to the first largest integer of this group so that the total including short chords and coincidences is exactly $M_iM_k$. All weights stay nonnegative. For $i=k$ this entry reserves at least $M_i/4$ in actual, unscaled units.
3. For $j=1,\ldots,159$ use the integer recurrence for $b^j C_j^7(a/b)$. With scale 1000 round each of 31 contributions down and reserve $0.006$ of the diagonal masses $M_i$ from coincidences. Each off-diagonal entry has rounding error below 31 because there are 31 distinct-site contributions including the 24 long ones. On the diagonal, the spare coincidence contribution is also rounded down. All diagonal rounding errors have the favourable sign. Subtract $217$ on the scaled diagonal to cover all off-diagonal rounding by row sums. The leading principal determinants are positive by fraction-free elimination.
4. For $j\ge160$ all angles from distinct sites have cosine of magnitude at most $4/5$. The Laplace integral for $Z_j$ bounds its absolute value by
$$
 B=\mathbb E[(16/25+9z^2/25)^{80}]
$$
where $z$ is the first coordinate on the unit sphere in $\mathbb R^{15}$. Its $2k$th moment is $(1/2)_k/(15/2)_k$. After normalization by $\sqrt{M_iM_k}$ the total absolute contribution from distinct sites has norm at most $B\sum_i M_i<1/5$. Coincidences give the identity.

Finally let $\lambda=4\theta/5$. Scale all distinct-site weights by $\lambda^2$ and the coincidences of opposite length zero in $T_{ii}$ by $\lambda$. To keep the exact totals, remove $\lambda(1-\lambda)M_i$ at the reserved long chord on each diagonal. This is affordable since $(1-\lambda)/\lambda\le1/4$. For each positive degree it adds a nonnegative multiple of $1-Z_j(t)$ to the diagonal relative to the scaled test. Use the same change in every ordering. This proves the claim on the whole interval.

This local table makes no assertion of global Fourier positivity at the enlarged masses or of any realization by sites. Its nonintegral counts alone rule out determinism for genuine unweighted sets. The proof is a limit on the local comparison above, and all its data can be checked without any of the earlier obstruction calculations.
## Independent check and discovery

The command `python -B cross.py` uses python-flint to expand the Laplace integral for each harmonic in powers of the cosine. This check reads the old pair from [the original table](../../../../uniqueness/cyclic/data.txt), recomputes all matrices with 420-bit balls and checks the same margin by Schur complements. The uniform tail norm bound is below 0.119391.

The optional program `find.py` uses NumPy, SciPy and CVXPY with Clarabel to write a candidate to `candidate.txt` in the current directory. It only optimizes the first thirty angular matrices and has no guarantee of returning a solution, or the same solution. The approximate optimum reported a solver accuracy warning here, but the rounded coefficients reproduced the stored 756 integers. All checks of the certificate are independent of this discovery step.
