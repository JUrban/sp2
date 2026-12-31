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
## Update after the first comparisons

The projection bound simplifies a lot. For $K$ nonempty translate it to a subgroup so all exterior labels in question are singular. Then the phase of a squared distance is just the negative bilinear product. The cosine form only sees the even part of the indicator and the sine form only the odd part. With $N$ labels, the two squared norms are $(N\pm|E\cap(-E)|)/2$. The pointwise inequality
$$
 1\le(5\cos(2t)+\cos(4t))/6+\sqrt3\,|\sin t|
$$
follows by maximizing $3x-4x^3/3$ for $0\le x\le1$. All three character matrices have norm $\sqrt{|G|}$, and the sine has one sign. Thus $N\le (1+\sqrt3)\sqrt{|G|}/2<1.4\sqrt{|G|}$. For $K$ empty the earlier 3 suffices. This argument works in any odd module. In a reduction with $h>1$ one may discard each anisotropic primary part not dividing $k$ when $K$ is nonempty, since it is then the entire corresponding primary part and has no nonzero singular element.

On the unimodular grids the only refinements needed are as follows.

* At prime $k$ retain $c_k=1-1/k$. At nine retain $c_k=1$ by the field case, two opposite axes, or the cyclic order-nine lift. At fifteen project the singular labels into each of the split planes of orders 9 and 25. For the four choices of two axes use at most $5/4$ of the eight possible pairs of nonzero coordinates in total. In any active row meeting both columns, each cell uses at most half the second coordinates because opposite values cannot both meet the other axis. The same holds for columns. With three active cells the bound is $1/4+1/2+1/2$. Add at most six labels for the two zero-coordinate parts, giving 16. All others use $1.4$.
* For $k\ge25$ use $F_K\le 260.75/k$ up to $F=15.6$. Above that some pair in $X$ is odd by the real anchor theorem, improving the numerator to $196.75$. At 15 and 21 use the cyclic grid root bound. At nine use the cyclic grid three-clique or two isotropic ternary directions in the noncyclic case. At three improve to $10/82$ as sketched. First comparisons leave only $F<13$ and $k=3,5$. Incidence on that layer suffices.
* Off the grids, improve the determinant comparison at twelve to fraction $1/6$. Otherwise at least 116 roots built of components $A_j$ for $j\le4$ and $D_4,D_5$ force $D_5^3$. A full rank root lattice with an extra $A_1$ has impossible determinant. Otherwise $D_5^3$ is primitive, since any nonzero isotropic discriminant class of its three factors is a pair of order-two classes, introducing a new root. A generator modulo this primitive sublattice would have squared perpendicular projection $12/64$ while the parallel projection has squared length in quarters. This is impossible.
* In the second comparison sort label restrictions within the chosen layer as in the main estimate, separating the empty from nonempty intersections. All cases except $n=h=5$, $k=3,9$ then close. There $F<13.45$ and a layer of index nine carries mass above 10.3. All hyperplanes containing it together have exterior mass at most $4(2/3)A$ by the four ternary directions or, if cyclic, by the two nested layers. Another incidence excludes the remainder.

A counting correction for the first rough screen. There were 19 preliminary combinations, 18 after the determinant-twelve improvement. The final counts should come from the rational checks.
