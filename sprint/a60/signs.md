# Independent pair grids at squared cutoff 1.2499, with tolerance $10^{-34}$

**Theorem.** Take full layers $\{p\}\times(x_p+U_pD_7)$ at minimum separation $\sqrt2$ in $\mathbb R^2\times\mathbb R^7$, with arbitrary orthogonal $U_p$. A pair is relevant if its sites and a third projected site lie in a common open $1/\sqrt2$-disk. A link is a relevant pair of squared projected distance **strictly below $1.2499$**. Assume on each link that all differences between the internal centers of its two layers lie within Euclidean distance
$$
 e=10^{-34}
$$
of a half-grid through zero in orthonormal coordinates chosen separately for that link. In particular it suffices to have the two layers' internal centers within $e/2$ of some translated half-grid per link. Then upper number density is at most one, sharply. The [four-class construction](../../local/d7-four-shift-fibers.md) attains it.

We prove the stronger finite assertion
$$
 2\,\operatorname{area}(U)-|F|\ \ge\ 10^{-23} n,
 \qquad U=\bigcup_{p\in F}B(p,1/\sqrt2),
 \tag{1}
$$
for every finite family $F$. Here $n$ counts the sites incident to any far relevant pair, with “far” defined below by an internal deviation above $.005$. By [the bounded-tile count](../a01/README.md) this suffices. Passing to finite subsets cannot add relevance tests.

This improves the tolerance in [the window argument](windows.md) by using only small local charts and a randomized choice of the selection rule. The proof uses the [local angular estimates](ledger.md) and their [two-link consequence](paths.md), with the precise local modifications in [stable.md](stable.md). The window averaging step is unnecessary.

## A sign on actual cube classes

Write $A=x+U\mathbb Z^7$ for the cube class containing an internal layer, $L_A=U\mathbb Z^7$ and $A^*=x+U\mathbf1/2+L_A$ for its opposite. These are intrinsic, since the unit vectors of $L_A$ recover the frame up to signed permutation. For two classes $A,B$ with origins $x,y$ put
$$
 d(A,B)=\min_{G\supset L_A+L_B}\operatorname{dist}(y-x,G),
$$
where $G$ ranges over orthogonal images of $\tfrac12\mathbb Z^7$. Set $d=\infty$ when no such grid exists. For a fixed frame there are finitely many eligible grid orientations up to signed permutation, since in their coordinates each column of that frame has half-integral entries and norm one. The origins may be changed by arbitrary vectors of their respective cubic lattices. The value is also unchanged on replacing either class by its opposite, since the row types of each half-integral orthogonal matrix put $U\mathbf1/2$ on the grid. A **far pair** has $d(A,B)>.005$, including $\infty$.

For $d(A,B)\le.02$ there is exactly one vector $v$ within $.02$ of $y-x$ on any eligible grid, taking the union over grids. Indeed such vectors have coordinates in $\tfrac14\mathbb Z^7$ in the frame of $A$, and $.04<.25$. Translate $B$ by $v-(y-x)$, making the two classes compatible. Define $k(A,B)$ to be the intrinsic distance $K$ on that compatible pair from [the pair-dependent completion](../a53/rotation/README.md#completion-on-all-cube-classes). This is symmetric since reversing the vector only changes which common translation is used. It is independent of origins and satisfies $k(A^*,B)=7-k(A,B)$ by opposition on compatible classes and the same vector-uniqueness argument. At $d=0$ it agrees with the original compatible distance.

Choose a threshold $T_0\in[.01,.02]$ and a phase $u\in[0,1)$, shared throughout the finite family. For each cubic lattice $L$ choose one unit vector $w(L)$, for instance lexicographically first. Give each class the color
$$
 c(A)=(-1)^{\lfloor 2(w(L_A)\cdot x+u)\rfloor}.
$$
This is independent of the origin representative and $c(A^*)=-c(A)$. Define a symmetric sign $S(A,B)$ as follows.

* For $d(A,B)\le T_0$, take positive sign when $k(A,B)\le3$, negative otherwise.
* For larger $d(A,B)$ take $c(A)c(B)$.

The sign reverses on replacing either class by its opposite. Consequently on **any** collection of cube classes, set $K$ to its intrinsic value on compatible pairs, and to three or four on incompatible pairs according to positive or negative sign. This is precisely an allowed choice of the [independent-grid metric completion](../a53/rotation/README.md#completion-on-all-cube-classes), because the signs alternate correctly on every opposing orbit pair. Its distances satisfy triangle inequalities and every perimeter is at most 14. Selection by $K\le3$ agrees with the sign, including at equal classes. The separation estimates for this completion will be used only after local rounding.

## Stable pairs and deletion

Put $\rho=10^{-32}$. A relevant pair is stable if its sign cannot change when each origin is moved by at most $\rho$ while keeping the frames fixed. For $d\le.005$ this holds for every choice of threshold and phase. Indeed the distance changes by at most $2\rho$ and the unique quarter vector stays the same since $.04+2\rho<.25$. More generally whenever both original and perturbed pairs use the first sign rule, their signs agree by the same uniqueness.

Take independent uniform random $T_0,u$ on the indicated intervals. For each far relevant pair, mark both endpoints for deletion if at least one of the following occurs.

* $|d-T_0|\le2\rho$ (never when $d=\infty$).
* The phase argument $w(L_A)\cdot x+u$ or its analogue at the other endpoint is within $\rho$ of $\tfrac12\mathbb Z$.

The total probability is at most $400\rho+8\rho$. Any surviving relevant pair is stable. This uses the Lipschitz bound for $d$ in the fixed frames and the unit lengths of the chosen $w$ vectors. Recompute relevance after deletion if necessary. Only earlier relevant pairs remain.

Projected sites have minimum separation $1/2$, by [rounding in one layer frame](../lead/layers/full.md#local-charges). Fewer than 50 sites lie in each disk of radius $\sqrt2$, by disjoint open disks of radius $1/4$. Thus there is a choice with the number $b$ of deleted sites at most
$$
 b\le 50\cdot408\rho\, n .
$$
Let $F'$ be the surviving family, $n'$ its number of sites incident to far relevant pairs, and $U'$ the union of its disks. Then $n'\ge n-50b$, since each lost far incidence removes at least one site of a witnessing triple, within $\sqrt2$ of the site in question.

## Small charts suffice after deletion

On any subset of at most 50 surviving sites, round all links between them, using relevance in $F'$. On each link $ij$, both translation lattices are on the witnessing grid through zero by taking multiples as in [the rotation proof](../lead/layers/full.md). In that grid's frame the matrices of the two layers are half-integral by the row norm argument. In particular $U_i^\top U_j$ is quarter-integral and the rounded difference $v_{ij}$ within $e$ of $x_j-x_i$ has coordinates in $\tfrac14\mathbb Z^7$ in frame $U_i$. It is independent of the eligible grid. Similarly $v_{ji}=-v_{ij}$.

Sum these differences along spanning trees of the link components, keeping the root shifts unchanged. The resulting errors have norms at most $50e<\rho$. Every simple cycle of $m\le50$ links sums exactly to zero, since the sum has norm at most $me<4^{-m}$ and lies in $4^{-m}\mathbb Z^7$ in its starting frame, by multiplying successive quarter matrices. Thus the rounded positions agree with the stipulated differences on every link, which gives compatible classes there. Any two charts including the same connected set of links agree on that set up to common translation of their rounded origins. Other origins can differ across charts.

Apply the sign construction with the same $T_0,u$ to the rounded classes. By stability **all relevant selection decisions agree with the signs of the actual classes**, in every chart. Every relevant weak pair of rounded classes has squared separation at least $1.2499$, since links are compatible. These are the hypotheses used in [the stable-family lemma](stable.md), which gives
$$
 2|U'|-|F'|\ge 5\cdot10^{-23}n'.
$$
Therefore
$$
 2|U|-|F|\ge 5\cdot10^{-23}(n-50b)-b\ge10^{-23} n.
$$
This proves (1).

## Verification

The arithmetic uses the two scripts of [the local estimate](windows.md#verification), with logs [here](windows.log) and [here](robust.log). Run from the repository root with assertions and python-flint.

```sh
venv/bin/python -B sprint/a60/windows.py
venv/bin/python -B sprint/a60/robust.py
```
