# Barnes–Wall sharpness for a finite set of distance bands

**Theorem.** There are a finite $R$ and an $\epsilon>0$ with the following property. Take any packing of unit balls in $\mathbb R^{16}$. Suppose its centers satisfy
\[
  |p-q|\le R\quad\Longrightarrow\quad
  \operatorname{dist}(|p-q|^2,2\mathbb Z)\le\epsilon.                 \tag{1}
\]
Then its upper density is at most $\pi^8/(8!\,16)$. Barnes–Wall attains this density. A periodic packing attaining it must belong to the [exact equality list](equality.md) up to isometry.

This is an existence result about **open ranges of allowed distances** (one can use the strict inequality in the conclusion of (1)). There is no prescribed ambient lattice, and pairs beyond the cutoff are unrestricted. Neither the radius nor the tolerance is estimated here. For *zero* tolerance there is a separate [explicit cutoff of 4000](localize.md). The unrestricted problem remains open.

The proof uses the [degree-57 Poisson certificate](even.md), the [local averaging lemma](localize.md), and the [local volume identity](local-stress.md) for all the [rigid equality references](perfect-rigidity.md). We give the compactness and error estimates below. Constant names are local to this note.

## 1. Limits and recognition

If the theorem failed, there would be a sequence $Y_i$ of periodic packings satisfying (1) with $R=i$, $\epsilon=1/i$, each either denser than the claim or at equality outside the list. Indeed, from an excess of upper density one can take arbitrarily large finite cubical patches with the same strict excess up to an arbitrarily small error. Otherwise covering balls with cubes would rule out the excess. Repeat one such patch with gaps greater than $i$, chosen negligible compared with its side. A periodic counterexample at equality requires no modification. Use arbitrarily large multiples of the periods throughout. In particular we may work on flat tori of injectivity radius tending to infinity. The local averaging lemma holds on these just as on cubical tori, since its integrals near any point involve only bounded Euclidean balls and its integrations by parts have no boundary term.

Use the topology of local convergence of point sets of separation at least two, equivalently vague convergence of their counting measures. This space is compact and metrizable, allowing the empty set. Indeed bounded balls have uniform finite counts, and a diagonal subsequence argument identifies the limiting separated points on all interiors. Matched points converge in position on bounded regions, allowing a fixed extra margin at the boundary. All local limits of translates of the $Y_i$ belong to the closed space $\mathcal E$ of separated sets having even squared distances for **all** pairs. Write $\mathcal P$ for all translates and rotations of the [reference list](equality.md). This set is compact by periodicity and finiteness of the list.

Fix a metric inducing the local topology. Choose $\theta>0$ small enough that every $Z\in\mathcal E$ of distance at most $2\theta$ from $\mathcal P$ agrees exactly with some reference copy on a prescribed large ball about 0. Here we may prescribe the ball first. Otherwise take a sequence of counterexamples converging locally to a reference. On a larger ball the matched finite point configurations eventually have **identical** pair distances, since both squared distance sets are even integers. They include an affine basis, so an isometry tending to the identity matches them and gives exact agreement on the smaller ball. Choose the prescribed radius larger than the recognition radius in [the local identity](local-stress.md) plus 20. Thus two such matches at centers within distance four give the very same reference copy on the whole space, by agreement on a sufficiently large ball.

On each large torus take a maximal 1-separated net and its Voronoi cells. The cells lie in the unit balls about their centers and contain the radius-$1/2$ balls up to their boundaries. Call a net center $b$ bad if the distance of $Y_i-b$ from $\mathcal P$ is at least $\theta$. Denote the bad centers by $\mathcal B$ and their number by $N$.

We will use two uniform consequences of compactness.
* On every fixed radius, every patch of $Y_i$ approaches one from $\mathcal E$, uniformly in the center. For patches at bad centers one may require the limiting models to have distance at least $\theta$ from $\mathcal P$.
* For every fixed $A$, a patch of radius $A$ at distance greater than $A+10$ from $\mathcal B$ approaches a full reference patch uniformly as $i\to\infty$.

The first assertion follows by taking a contradicting subsequence of centered sets. For the second, pass also to a limit of the recentered nets. They cover by unit balls. Every net point in the region used for the match is a limit of good points, so the exact limit has the recognition property above at that point. Follow segments using nearby net points at steps at most four to see agreement with a single reference. This gives full matching with an interior margin and proves the assertion by contradiction. In particular this argument uses only one fixed recognition radius before $A$ is chosen.

## 2. A uniform positive gain at defects

Use the smooth function $f_Z=1-16\eta*\mu_Z$ from [the local identity](local-stress.md). On compact regions it varies continuously in $Z$. There are constants $B\ge11$ and $\gamma>0$ such that for every $Z\in\mathcal E$ some probability measure $K$ supported on the radius-$B$ ball satisfies
\[
 K*f_Z\ge0\ \text{everywhere},\qquad
 K*f_Z\ge\gamma\ \text{on }B_5(0)\quad
 \text{if }\operatorname{dist}(Z,\mathcal P)\ge\theta .                 \tag{2}
\]

Here are details of uniformity. For the empty set take the unit point mass. Otherwise start with the kernel of [§1 of the finite-range proof](localize.md#1-local-averaging-kernels), taking the lattice generated by the whole set after anchoring one site. It is discrete in its span, even for an infinite set, by the integral pairing argument. The estimate applies globally after smoothing. In transverse dimension $q>0$ the volume comparison is strict by a uniform factor since $v_q(9/4)^q>2^q$. In the remaining case the chosen subspace has rank 16. The generated lattice has covering radius at most 9, minimum at least $\sqrt2$, and there are only finitely many possibilities up to orthogonal transformations. Indeed in reverse rounding the independent vectors used to choose the subspace may be reduced by integer combinations of their predecessors to lengths at most 9 without changing their orthogonalized lengths. Their integral Gram matrices then range over a finite set. Every possible generated lattice lies between the sublattice they span and its dual, leaving finitely many possibilities.

For these initial kernels there must be a fixed ball on which the nonnegative function $K*f_Z$ has integral bounded away from zero for all models at distance at least $\theta$ from $\mathcal P$. If not, take a contradicting sequence with integral on growing balls tending to zero. Pass to a local limit of the sets, a fixed lattice type, converging frames and converging lattice offsets modulo fundamental cells. The initial kernels in the rank-16 case are the corresponding rotations of a fixed Voronoi and root average. Thus the limit is a subset of a translate of the limiting lattice with $K*f_Z=0$ everywhere. Before smoothing by $\eta$ the nonnegative deficit must then vanish almost everywhere. On the interior of each Voronoi cell the unsmoothed average is the corresponding weighted root count divided by $(c+R_\mathrm{roots})$ and the covolume. Consequently both the lattice inequality and every root count are saturated. By [the equality argument](equality.md) the limit is in $\mathcal P$, a contradiction. An empty limit has deficit one and cannot occur either. Convolving once more with uniform volume on a ball larger by five than the fixed ball of positive integral proves (2).

Enlarge $B$ once more to include the supports of the following kernels for every reference $X$. Choose a bounded fundamental region of its period lattice, in the coordinates of the copy, and convolve its uniform probability measure with itself 18 times. Denote the result by $J_X$. For any continuous periodic function $u$ of mean zero for those periods and polynomial $Q$ of degree at most 17 we have
\[
 J_X*(Q u)=0.                                                       \tag{3}
\]
For example, the transform of one average vanishes on the nonzero dual lattice. Its eighteenth power and all derivatives through order 17 therefore vanish there. The assertion follows first for individual nonconstant Fourier characters and then by uniform approximation on the period torus, since the averaging support is bounded.

## 3. Correcting the field in good regions

Take $H$ large compared with $200B$ and all the fixed radii required in the local identity, leaving room for the interior margins. We will increase it by a fixed amount if necessary before sending $i$ to infinity. Let $d(x)$ be distance from $\mathcal B$, identically infinity if it is empty. Choose $\chi$ by smoothing the indicator of $d\ge2H$ with a fixed smooth probability bump dilated to radius $H/4$. Thus $\chi=0$ for $d<7H/4$, $\chi=1$ for $d>9H/4$, and each derivative of order $j\ge1$ is $O_j(H^{-j})$, independently of the shape or number of defects.

For large $i$ the field $F_{Y_i}$ of the local identity is defined throughout a neighborhood of the support of $\chi$ by §1. Define on the whole torus
\[
 f'=f_{Y_i}-\operatorname{div}(\chi F_{Y_i})
\]
with zero correction off that neighborhood. Its integral is unchanged. For $d>9H/4$ this is the nonnegative surplus of the local identity. We exhibit for each $s$ a probability kernel $K_s$ of radius at most $B$, and estimate $K_s*f'$ on $|x-s|\le179B$.

* If $d(s)\le H$, there is no correction within range of these evaluations. Choose (2) for the limiting approximation in $\mathcal E$ at the net center of the cell containing $s$. For fixed $H$ the average is at least $-o_i(1)$ uniformly, and on a bad cell it is at least $\gamma/2$ for $|x-s|\le1$. This uses continuity after smoothing and §1 on a fixed enlarged ball. 
* If $d(s)\ge3H$, take a point mass at zero. The average is nonnegative by the local identity.
* Otherwise the required neighborhood is close to a full reference $X$ by §1. Choose $K_s=J_X$. The expression for $f'$ on that neighborhood differs uniformly by $o_i(1)$ from
\[
 (1-\chi)f_X-\nabla\chi\cdot F_X .
\]
Indeed $\operatorname{div} F_X=f_X$ and the local fields converge with first derivatives. Both $f_X$ and each component of $F_X$ are periodic of mean zero. For $f_X$ this follows from its density, and for $F_X$ from inversion symmetry. At the point of evaluation Taylor expand the multipliers through degree 17. The polynomial terms vanish by (3). The remainders give at most $C H^{-18}$ in absolute value, with $C$ independent of $H$ and $i$ since the reference bounds and $B$ are fixed.

The two model selections can be made once per net cell for each of the relevant cases, using one extra unit of radius. Thus the family is measurable. All $o_i(1)$ terms here tend to zero uniformly for fixed $H$.

## 4. Absorption

Every possibly negative average in §3 occurs at $d(x)<4H$. Add to $f'$ a smooth nonnegative function $h$ equal to $C H^{-18}+o_i(1)$ on $d\le 4H+B$, zero on $d\ge5H$ and nowhere larger than this value, using a nonnegative error bound for the little-oh term. One can use the same smoothing construction as for $\chi$. Then $K_s*(f'+h)\ge0$ on $|x-s|\le179B$ for every $s$, and
\[
 \int h\le C_1 N H^{16}(C H^{-18}+o_i(1)).
\]
In particular the exponent 18 gives a gain over the volume exponent 16.

Apply the [local averaging lemma](localize.md#2-a-lemma-on-local-averages) in units of $B$. In the original coordinates its quantitative conclusion is
\[
 \int(f'+h)\ \ge\ \frac14\iint
 B^{-16} w((x-s)/B)\,[K_s*(f'+h)](x)\,dx\,ds\ \ge\ c_0 N ,
\]
where $c_0>0$ is fixed independently of $H$. Indeed each bad cell supplies a uniform volume of parameters $s$, the averages are at least $\gamma/2$ there on $|x-s|\le1$, and the partition bump $w$ is strictly positive near 0. First choose $H$ so large that $C_1 C H^{-2}<c_0/4$, then choose $i$ sufficiently large. It follows that
\[
 \int f_{Y_i}=\int f'\ge c_0 N/2.
\]
If $N>0$ this contradicts density at least $1/16$ in number. If $N=0$, the local volume identity applies everywhere and forces the claimed bound with equality only on the list. This also contradicts the choice of sequence, completing the proof.
