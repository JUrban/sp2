# Weighted BV3, reciprocal polynomials and the diagonal kernel

See [the joint angular proof](JOINT.md) for the strongest results here, with [verified endpoints](joint.log) for 9D through 12D.

This directory also contains two sets of work on unrestricted packing bounds. [The seed files](seeds/) support the hybrid power and nested-shell fits of [a09](../../a09/strong/README.md). Separately, [variance.py](variance.py) verifies the trivariate calculation below. It explores how much more weight one can give neighbors at intermediate radii. The gains over power weighting at the same cutoff are small because the radial inequality has slack there. See the [merged table](../../results.csv) for the promoted bounds.

With minimum separation 1 and squared cutoff $T=1/(2-2c)$, $1<T<2$, let $q(a)$ be the retention probability at squared distance $a<T$, zero otherwise. The [power-weighted proof](../../a19/bv3/README.md) takes $q(a)=a^{-k}$ inside the cutoff. Here we permit
$$
 q(a)=1/R(a),\qquad R(a)=1+\sum_{j=1}^m c_j(a-1)^j,\qquad c_j\ge0
$$
for integer $c_j$. Each is supplied in the corresponding list in the field **coeffs**, starting at degree one.

## Retaining two variance terms

Use the BV3 notation $G_k,F,S,B,a_k,p,N$ of the [average degree proof](../../a09/strong/README.md), at the same cosine cutoff $c$. For one center, write $x_{ij}$ for cosines between its neighbor directions. Independently retain the neighbors with probabilities $q_i=q(a_i)$, and let $M$ be the number retained. Set
$$
 W=\sum_i q_i,\qquad V=\sum_i q_i(1-q_i),\qquad A=1+\sum_k a_k,\qquad D(x)=F(x,x,1).
$$
For each nonconstant normalized harmonic $P_k$, positivity of its kernel on the full neighbor set gives
$$
 \sum_{i\ne j}q_i q_jP_k(x_{ij})\ge-\sum_i q_i^2=-W+V .
$$
This strengthens the expected unweighted estimate by $V$. Also $\mathbb E M^2=W^2+V$. These are the corrections used in [a09's hybrid power fits](../../a09/strong/power.py).

For the triple sum there is a further positive contribution. Fix neighbor $i$ and use the matrix
$$
 K_{j\ell}=F(x_{ij},x_{i\ell},x_{j\ell})
$$
on the entire neighbor set. It is positive semidefinite by the projection and entrywise product argument in the BV3 proof. In particular $D(x_{ij})=K_{jj}\ge0$. Conditional on $i$ being retained, the indicator vector $I$ has mean $w$ with $w_i=1$ and $w_j=q_j$ for $j\ne i$. Its other coordinates remain independent. Hence
$$
 \mathbb E[I^tKI\mid I_i=1]=w^tKw+\sum_{j\ne i}q_j(1-q_j)D(x_{ij})
 \ge\sum_{j\ne i}q_j(1-q_j)D(x_{ij}).
$$
Multiply by $q_i$ and sum over $i$. Compared with merely using nonnegativity of the retained triple sum, this strengthens the lower bound on the pair terms by the displayed diagonal contribution. More explicitly, on each retained set the proof with $B$ gives
$$
 \sum_{i\ne j\ {\rm retained}}p(x_{ij})\ge M(M-N)
 +\sum_{i,j,\ell\ {\rm retained}}F(x_{ij},x_{i\ell},x_{j\ell})
 +\sum_k a_k\sum_{i,j\ {\rm retained}}P_k(x_{ij})
$$
after dropping the nonnegative quadratic form from $B$. Taking expectations and symmetrizing the last diagonal correction proves
$$
 \sum_{i\ne j}q_i q_j\left(p(x_{ij})-\left[1-\frac{q_i+q_j}2\right]D(x_{ij})\right)
 \ge W^2-NW+AV.
$$
This remains true after increasing $N$ to the next multiple of $10^{-6}$.

## Sign after summing over centers

Use the finite-window or enlarged-period convention in the power-weighted proof. For a missing opposite edge the cosine is at most $1/2$, and the checker verifies $p<0$ on $[-1,1/2]$. Subtracting a nonnegative amount preserves the sign. For three present edges with squared lengths $a,b,d$, write $x_a=(b+d-a)/(2\sqrt{bd})$. After summing the contributions at the three centers and removing the positive factor $2q(a)q(b)q(d)$, the required inequality is
$$
 \sum_{\rm cyc} R(a)\left[(p-D)(x_a)+\frac{q(b)+q(d)}2D(x_a)\right]\le0 .
$$
Order the lengths and write $a=s$, $b=sU^2$, $d=sV^2$ with $1\le s\le T$ and $1\le U\le V\le\sqrt T$. We enlarge the domain by imposing the two upper bounds independently, retaining the inside formula for $R$ throughout. This includes every triangle with all three edges present.

[trivar.py](trivar.py) sets $h=\max(\deg p,\deg D)$. With common cosine denominator $2UV$ the numerators in order are
$$
 U^2+V^2-1,\quad U(1+V^2-U^2),\quad V(1+U^2-V^2).
$$
Multiply the cyclic sum by $2R(a)R(b)R(d)(2UV)^h$ and the positive polynomial denominators of $p-D$ and $D$. This gives the integer polynomial **poly**. Before clearing the cosine and scalar denominators, its summand takes the form
$$
 R(a)^2[2R(b)R(d)(p-D)(x_a)+(R(b)+R(d))D(x_a)].
$$

For exact sign checking choose dyadic upper endpoints $1+\sigma>T$, $1+\rho>\sqrt T$ with denominator $2^{16}$. Substitute
$$
 s=1+\sigma z/(1+z),\qquad V=1+\rho y/(1+y),\qquad U=1+(V-1)x/(1+x)
$$
for $x,y,z\ge0$. Clear powers of $1+z,1+y,1+x$ at degrees respectively $\deg_s$, maximum total $U,V$ degree, and maximum of the two individual $U,V$ degrees. The remaining dyadic denominators are cleared at full degrees. The resulting integer coefficients are all strictly negative. Boundary values follow by continuity.

In detail, for any degree bound $b$ translation by 1 uses the matrix $L_{ij}=\binom ji$. Scaling by a fraction $r/e$ and clearing $e^b$ uses diagonal multipliers $r^i e^{b-i}$. Substituting $z/(1+z)$ and clearing $(1+z)^b$ then uses $Z_{ij}=\binom{b-j}{i-j}$. Binomial coefficients vanish for inadmissible indices. The verifier applies these matrices in the $s$ variable first. For each resulting slice it translates both remaining coordinates. The monomial $(U-1)^i(V-1)^j$ then enters the matrix at row $i+j$, column $i$, because of the triangular substitution. The last two transforms are as in [a19's triangle test](../../a19/bv3/triangle.py).

## Assembly and replay

The overall sum of the left side in the improved pair estimate is nonpositive. The tangent $W^2\ge2NW-N^2$ gives the average degree bound
$$
 \mathbb E_{\rm centers}\sum_i [q_i+\gamma q_i(1-q_i)]\le N,\qquad \gamma=A/N .
$$
Thus the radial calculation can use the allowance $[q+\gamma q(1-q)]/N$ per unit of cost, with derivative $-R' q^2[1+\gamma(1-2q)]/N$. The proof uses the angular, Fourier positivity, pair and ray tests of the [earlier verifier](../../a09/replay.py) with this allowance. The BV3 matrices and three-variable sign use the same pinned C11 checker and reconstruction as a19.

From the project root, with python-flint and a C11 compiler available, run

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 13 venv/bin/python -B sprint/a02/bv3/variance.py
~~~

The floating-point optimizers play no part in this replay. The code **vf.py** is an optional numerical refit based on a19's **weighted_fit.py**.

## Seed provenance

At degree 12 the files named **s10_.55_12_p.json** and analogues in [seeds](seeds/) are numerical discovery inputs, including intermediate polynomials. Some require scaling their matrix blocks before the three-dimensional sign check succeeds. They are not certified endpoints. The corresponding **_f.json** files contain full power-weighted fits. The initial runs used a19 at 21cd12f with the command **bash search_weighted.sh 10 .55 12 32** and analogously for 11 and 12. The .57 runs used 36 steps and the .55 mesh as a warm start with trim 480. For the later .552 searches use the warm-start code from a19 at bd40999. The narrowing, block rescaling, moment checks and radial replay for power-weighted candidates follow a19's proof. The separate reciprocal witnesses under [variance](variance/) use the proof above.
