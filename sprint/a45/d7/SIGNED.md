# A signed correction for seven-dimensional packings

The unrestricted density is strictly below **0.316157922675969** under the same external inputs as [the original calculation](README.md), including [Astra 39's exterior estimate](../../a39/README.md). Here the local gain increases to **750 millionths**. Run the entire extra check from the repository root with

~~~sh
venv/bin/python sprint/a45/d7/signed_verify.py
~~~

See [the replay](signed_verify.log). The verification uses exact arithmetic for the angular, radial and count inequalities, then Arb for the endpoint. As before, this is a computer-assisted mathematical proof. It uses Hesse's [pinned 7D proof](https://github.com/janahesse580-star/sphere-packing-7d/tree/cdcbd96729f96af0f2a95ff294624ad380a4825d) and its unchanged [coefficient data](coeff.json), with attribution and licensing as in [the main calculation](README.md#certificate-attribution).

## The local inequality

Use the notation and scaling of the original calculation. Put $n=n_2$ and let $G_l$ be the normalized degree-$l$ Gegenbauer polynomial in dimension seven. A further nonnegative term available there is
$$
 M\sum_{l=0}^2 (N_l-n_l)\sum_{\{i,j\}\subset I_l}p_l(u_{ij}),
$$
since the pair sign test pays $N_l-2$ times the price at level $l$, of which only $n_l-2$ copies are used. Suppose $132\le n\le170$. Write $\gamma_l$ for Hesse's coefficient of $(u-1/2)_+$ in $p_l$. For a triple of largest shell $s$ use
$$
 \kappa_s=\frac{M}{168}\left(244\gamma_2+50[s\le1]\gamma_1\right),\qquad
 \tau'_s=\tau_s+\kappa_s\sum_{u=x,y,z}(u-1/2)_+ .
$$
Each pair in $I_2$ occurs in at most 168 triples, and for $s\le1$ it is also in $I_1$. Thus the local improvement over the original Hesse bound is at least
$$
 M(Q_2+Q_3-\sum_i D_{s_i}(d_i))+\sum_{\{i,j,k\}\subset I_2}\tau'_s(x,y,z).
$$

## The auxiliary kernel

Use [signed.json](signed.json), dividing all entries of the seven blocks $C_j$, the coefficients $g_l$ for $1\le l\le12$ and the scalar $\mu$ by $1000$ times the file's scale. At transverse degree $j$, let $P$ be the column of first-kind Chebyshev polynomials through degree $6-j$. Use the symmetrization $W(x,y,z)$ of
$$
 \sum_{j=0}^6 W_j(x,y,z) P(x)^\top C_j P(y)
$$
where $W_j$ is Hesse's transverse Gegenbauer kernel in six dimensions, as expanded in the original calculation. The symmetrization averages over the six permutations. Define
$$
 f(u)=W(1,u,u)=\sum_{l=0}^{12}f_lG_l(u),\qquad
 a(u)=f(u)+\sum_{l=1}^{12} g_lG_l(u).
$$
Two types of matrix sign tests will permit this kernel to have signed blocks. The required pointwise inequality is
$$
 W(x,y,z)+\frac{a(x)+a(y)+a(z)}{134}+\epsilon\le\tau'_s(x,y,z),\qquad
 \epsilon=\mu-0.000025.
$$
[auxiliary.py](auxiliary.py) expands the polynomials. [signed_verify.py](signed_verify.py) adds the left side without $\epsilon$, less the additional angular prices, to $U$ in the triple test. It uses degree 12 on each axis with the [polynomial overlap bounds](ENVELOPE.md). As in the original test, the target is rounded downward before comparison. The auxiliary blocks were selected by a sampled semidefinite optimization, adding further constraints at approximate maxima. The rational data and exact tests are sufficient by themselves.

## Positivity for every count in the interval

The constant denominator 134 lets us verify the triple inequality only once over the whole count range. To handle the number of copies of each pair, set
$$
 J=(n-2)/134,\qquad h_l=(J-1)f_l+Jg_l\quad (1\le l\le12).
$$
Then $J a=f+(J-1)f_0+\sum_{l=1}^{12}h_lG_l$. Define two signed sums including all repetitions,
$$
 Z_3=\tfrac16\sum_{i,j,k\in I_2}W(u_{ij},u_{ik},u_{jk}),\qquad
 Z_2=\tfrac12\sum_{i,j\in I_2}\sum_{l=1}^{12}h_l G_l(u_{ij}).
$$
The angular degree-zero block $C_0$ is positive definite. For $1\le j\le6$ let $T_j$ transform the corresponding Legendre column to $P$. The matrices
$$
 M B_{2j}+T_j^\top C_jT_j
$$
are positive definite. Hence adding $Z_3$ to $M Q_3$ preserves the lower bound $\sum_{l=0}^2 w_l n_l$ obtained from the augmented degree-zero terms.

In the radial basis let $v$ be the indicator of coordinates $0,4,8$ using zero-based indices, so $v^\top\phi(d_i)=[i\in I_2]$. For every $1\le l\le12$,
$$
 M A_l+h_l vv^\top
$$
is positive definite at both $n=132$ and $170$, thus also at every intermediate count by affinity. Consequently adding $Z_2$ to $M Q_2$ preserves its radial tangent bound. All matrix tests use exact leading principal minors.

Summing the tested pointwise inequality over unordered triples now gives
$$
 \sum\tau'_s\ge Z_3+Z_2+F(n),
$$
where
$$
 F(n)=\epsilon\binom n3
     -n\left(\frac{f(1)}6+\frac12\sum_{l=1}^{12}h_l\right)
     +\binom n2(J-1)f_0 .
$$
Indeed, a distinct triple contributes $W$ in $Z_3$, a pair contributes $f(u)$ and a single index contributes $f(1)/6$. Each pair occurs in $n-2$ triples in the term with $a$. The extra two-point sum adds its own diagonal $n\sum h_l/2$.

## Completing the volume estimate

The radial calculations of [linear.py](linear.py) use the same test as before with two new tangent columns. Let $C_b$ denote the intercept at slope $b$.

* For $n\le131$ discard the nonnegative triple contribution. The gain is at least $C_{200}-200\cdot131>833$.
* For $132\le n\le170$ use the signed sums. The gain is at least $C_{20}-20n+F(n)$, whose minimum on these integers exceeds 753.
* For $n\ge171$ use $\tau_s\ge0.001$ and the original nonnegative matrix sums and diagonal savings. This gives at least $0.001\binom{171}3>818$.

All cases give a strict gain of 750 millionths. Substitution of $0.000750$ for $0.000440$ in the [density quadratic](README.md#4-assembly-and-density) proves the stated endpoint.
