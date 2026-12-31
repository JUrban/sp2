# Summing on a binary projection before averaging on row labels

A possible replacement for the [field theorem](../field/ratios.pdf) on odd modules. Keep the notation of [the prime theorem](../field/prime.pdf) with any odd common denominator $m$ of squared distances under either orientation of the bands. On $G$ use $q(x)=|x|^2\bmod1$ times $4^{-1}$ in odd-order values. Let $S$ be a heaviest maximal integral row as before. Start with $n=h=u=A=1$. Then $S=S^\perp$, $|S|=s$, $|G|=s^2$, $B=U/\sqrt2$ and $2mM\subseteq 2B$.

## Layer argument

For each odd row label $i$ let $a_i$ be the affine dimension of its binary projections ($0$ if absent), $d_i$ the dimension of all binary projections $z$ having at least one exterior odd label incompatible with $i$ ($-\infty$ when empty). Use all actual sites. The binary estimate gives, for $v_i=s F_i$,
$$
  (v_i-1/2)_+\,2^{d_i-a_i}\le1/2 .
$$
For each exterior odd label $y$ put $\alpha_y=\max a_i$ over incompatible $i$. Its mass at any one binary projection $z$ is at most $2^{-\alpha_y}/s$. On $z$ form the nested sets
$$
 E_{za}=\{y\text{ occurring on }z:\ \alpha_y\le a\},\qquad
 K_{za}=\bigcap_{y\in E_{za}} H_y .
$$
Here $H_y$ is the affine layer of $S$ compatible with $y$. For $a\ge0$ use weight $2^{-a-1}$, so each label contributes from $a=\alpha_y$ on. For $i\notin K_{za}$ we have $a_i\le a$ and $z$ is among the projections counted in $d_i$. Thus
$$
 D\le\sum_{za}2^{-a-1}|E_{za}|/s,\qquad
 \sum_{za}2^{-a-1}(F-F_{K_{za}}-(1-|K_{za}|/s)/2)\le1/2.
$$
This avoids charging separate incidence estimates for each exterior column. For $D>T-F$ with $T=15.999$ there must be a nonempty $E$ on one projection with
$$
 (T-F)(F-F_K-(1-|K|/s)/2)<|E|/(2s).
$$

## Size and mass on one layer

If $K$ is nonempty, translate one of its labels to zero. Then $K$ is a subgroup of index $k\ge3$ in $S$. The image of $E$ in $K^\perp/K$ consists of singular vectors outside $S/K$ and its projection generates the dual of $S/K$. The reduced quadratic group has order $k^2$ and a specified singular lagrangian of size $k$. Each reduced label has at most $s/k$ lifts. All mutual quadratic distances lie in one closed half-interval by the common binary projection. Seek bounds $|E|/s\le c_k$.

* On any metabolic group try $c=2.4$ by a dual trigonometric polynomial with frequencies $1,2,4,8$. This covers $K$ empty or $k\ge81$ since $F_K\le 260.75/k$.
* At $k=p$ prime all the singular labels outside $S/K$ lie on a second singular line and give $c_p=1-1/p$. Use the [grid caps](../planes/planes.pdf) on $F_K$ and at three improve the accepted fraction from $1/8$ to $10/82$ using the [ternary root table](../../three/thirds.pdf). The 270-count has either a large coordinate clique or a factor with 126 roots.
* At $k=9$ seek $c_k=1$ via the sign restriction between two axes of the order-nine hyperbolic plane or the field theorem. For ternary two-dimensional normals use at least two isotropic directions, detecting at most 324 roots apiece, and at most 336 on any other. This gives more than 32 roots on the common layer.
* At the other composite indices below 81 classify the finite problems by the abelian type of the lagrangian. Use Fourier positivity on the whole group, additive restrictions on pairs of singular vectors, and root counts on the layer in the grid. In particular reduction of $E$ to elements of norm zero removes the earlier four-point counterexample modulo nine.

Outside $n=1$, the projected radical and the anisotropic quotient have to be retained. Use the same estimate with $A$ factors and $|K^\perp/K|=hk^2$. Before optimizing this verify the grid branch.
