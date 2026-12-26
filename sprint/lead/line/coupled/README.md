# Coupling the Hadamard and exceptional three-dimensional changes of frame

**Theorem.** In the [14D independent block theorem](../blocks.md), an additional allowed configuration of five frames consists of six common axes and the following two orthogonal blocks. The partitions of the five layers in the blocks need not agree.

* In a four-space $H$ one frame occurs three times. The other two frames differ from this one and may agree with each other. Every pair of different frames has relative matrix a Hadamard matrix divided by two, up to signed permutations.
* In a three-space $T$ there are two frames with multiplicities three and two. The relative matrix is $I-\frac23 J$ up to signed permutations, where $J$ is the all-ones matrix.

Any five such full $D_{13}$ layers at separation $\sqrt2$ have height span at least $1/2$. Consequently this case can be included in the local hypotheses for upper number density four, or center density $1/32$.

## Paying for the two blocks at once

Suppose we have a counterexample. Double and slightly stretch the heights, keeping span below one. Write $v$ for each resulting gap and $D$ for the infimal squared internal distance on that pair, so $4D>7$ and $4D+v^2\ge8$, strictly for unequal heights. Use doubled internal coordinates modulo two. Label the layers so the repeated frame of $H$ is on $A=\{0,1,2\}$, the outsiders being $3,4$. Write $U$ for the repeated triple of $T$, arbitrary among the ten triples.

Use $w(t)=52t^2/(16+36t)$, $p(t)=2(1-w(t)-w(1-t))$, $w_0(t)=7t^2/(3+4t)$ and $u(t)=1-w_0(t)-w_0(1-t)$ from [the three-dimensional scalar estimate](../../../a17/three/scalar.md). Our seven common columns consist of six internal axes and height. In $H$ use the frame of the pair if it agrees and either frame if it differs. In the latter case use either of the complementary lifts from [the Hadamard proof](../../../a17/rotation/mixed.md).


After fixing that choice on $H$, the six common axes and the four lifted coordinates play the role of the ten internal residuals in (1) of the scalar estimate. Indeed, arbitrary translations realizing the lift and the $T$ residual can be made first. We may correct one parity on the largest rounding residual in the ten coordinates or any agreeing $T$ axis, then both parities together on a common axis. In $H$ a flip on a lifted coordinate changes the translation on the frame in which the residual is expressed. It does not change the choice of lift modulo two. Hence (1) applies for every one of these choices.

This gives preliminary costs $w$ on the seven columns and $H$, $w_0$ on agreeing $T$ pairs, and the exact squared residual on differing $T$ pairs. On mixed $H$ pairs use the least charge over both frames and lifts. The total costs are at most
$$
 7\cdot6,\qquad 8+6\cdot2+4=24,\qquad
 3\cdot3+6\cdot11/9=49/3 ,
$$
respectively. These use the circle bound on common axes, the perimeter bound two per triangle coordinate within frames, and averaging of the complementary lifts. Thus the loss available over all columns and both blocks is at most $42+24+49/3-80=7/3$.

Let $L$ be the loss on $H$ alone. The key fact is that, on every triangle or triangle-to-outsider edge,
$$
 \sum_{i=1}^4 p(t_i)\le L
$$
in the coordinates of $A$ for either available lift. To check this, apply [the loss argument for $H$](../../../a17/rotation/block.md#distance-charges-and-loss) with $p$ in place of $\psi$. It uses the triangle inequality for $p$ modulo one, from symmetry, concavity and $p(0)=0$, as well as $p\le3/5$, all immediate from the formula for $p$. For the change between frames of the outside pair, the required bound follows for $0\le r\le1$ from
$$
 1-w(1-r)-p(r/2)
 =\frac{9r^2(117r^2-523r+474)}{(26-9r)(13-9r)(9r+8)}\ge0.
$$


In detail, in the $A$ coordinates the triangle loss dominates half of any one triangle edge's $p$ sum, while each mixed loss dominates a quarter of its own $p$ sum. The loss of the outside pair dominates a quarter of its $p$ sum in these same coordinates. This is immediate if its frames differ and follows from the displayed inequality and subadditivity if they agree. Each triangle edge can now use both paths through the outsiders as well as its own triangle loss. Each mixed edge can use itself and the three paths of length two, with the triangle loss split between two paths.

We have thus obtained the exact hypothesis (2) of [the scalar estimate](../../../a17/three/scalar.md), charging $p$ on the ten coordinates and $u$ on agreeing $T$ axes, on all edges except $34$. Use its piecewise linear function $f$ on the seven columns and on $H$, taking the lesser of both lifts in the $A$ frame. On $T$ use $g(t)=(t+t^2)/2$ on agreeing axes and the exact squared residual on differing pairs. For $34$ charge four for $H$ regardless of its frames. Indeed it can absorb the entire parity flip by rounding to one frame and using $4r^2+4(1-r)\le4$ at its maximum residual $r$. The other coordinates then require only their squared distances. This proves for all edges
$$
 8\le 4D_e+v_e^2\le \sum_{j=1}^7 f(t_{ej})+b_e+c_e,
$$
where $b,c$ are the final block charges on $H,T$.

## A finite contradiction

The 225 weights and [simultaneous rounding](../../../a17/three/README.md#weighted-rounding) apply to the seven common columns. Their seven balanced cuts sum to $N$. With the same strictness argument as there, for every weight $\lambda$ we require
$$
 \lambda\cdot(N+b+c-8\mathbf1)>0. \tag{1}
$$
This includes the case where the weighted height differences vanish, because the rounded height cut has positive weight.


For the first filter charge four on the outside pair of $H$, two on each mixed edge and four times the two largest triangle weights together on its triangle. This last bound uses $f(t)\le t$. Apply the corresponding bounds with $3,11/9,3$ on $T$. Enumerate the 11,440 multisets of seven cuts for every choice of $U$, retaining only those passing (1) with these upper bounds.

There are four possible refinements of the weighted $T$ bound. If a designated triangle edge has cost at most $3/8$, start by charging three each on the other two. Add $3/8$ times the positive part of the designated weight minus the lesser of the two others, using the triangle cost cap of six. This gives three cases. Otherwise all three costs are at least $3/8$. Write $S$ for their sum. Each of the two mixed stars from an outside vertex to the triangle has cost at most $9-S$ by [the three-point theorem](../../../a01/three/analytic.md), applied with origin at that outside vertex in the triple's frame. Thus in this last case subtract from the first bound at least
$$
 \tfrac23\min\{\text{least triangle weight},\
           \text{sum of the least weights on the two stars}\}.
$$
Indeed the triangle saves at least $6-S$ times its least weight and each star saves at least $(S-16/3)_+$ times its least weight.

For $H$ we use [the parity inequality and exact column maximization](../../../a17/rotation/finite.md) with $F=f$. The mesh proof applies because $f(t)-f(1-t)$ is strictly increasing and the knots are still on the same grid. The four-point test is rerun with $f$ as well. Split into the same four triangle patterns and their regular and irregular counts. The code tries a finite set of multipliers for each weight, including zero, testing nonnegativity, support on odd triangle edges and all incidence bounds. The choice may depend on the weight and the configuration. Thus every bound produced is valid separately and their minimum is valid.


The [checker](verify.py) uses the scale $K=9\cdot 2\cdot120000\cdot40$. The weights are at most 16, their multiples and parity multipliers at most 640. In a block column there are at most fifteen terms of magnitude at most $640\cdot2\cdot120000$ before multiplication by nine. All final sums have magnitude below $10^{13}$, so signed 64-bit arithmetic suffices. For each of 291,720 remaining cases some weighted upper bound in (1) is nonpositive, including exact ties in pattern $(2,2,4)$. This contradicts strictness. $\square$

## Replay

From the repository root with NumPy and assertions enabled, run

~~~sh
python -B sprint/a17/three/check.py
python -B sprint/lead/line/coupled/verify.py
~~~

The first command verifies the scalar and cut statements used for $T$ and the common columns. The second reproduces [the coupled checks](verify.log).

