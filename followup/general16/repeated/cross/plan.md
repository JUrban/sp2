# Cross counts on arbitrary translates

January 1, 00:03 UTC. The [fourteen-projection paper](../rank/mixed/all/README.md) restricts a Fourier table to the conflict set of one label. There is also a direct count on any two translates of one even lattice L. It does not need the binary rank to be high. Write $\Delta$ for the Gram determinant, $r$ for the radical dimension of $L/2L$, and $w$ for the difference of offsets. Let $X=w+A,Y=B$ with $A,B\subseteq L$. Assume $\sin(\pi Q(w+u-v))$ has one weak sign on all $A\times B$.

Normalize pair counts by $(256/\mathrm{vol})^2$ along growing balls (independent balls on each side also work with the product normalization). Count only pairs with $Q(w+u-v)$ nonintegral. Conjectured bound
$$
          2^r/\Delta\le 1
$$
and half this for $w$ of even or infinite order modulo $L^*$.

For $k$ the finite order of $w\bmod L^*$ split A by $t=w\cdot u\bmod1$. For each t the incompatible subset $B_t$ removes one possible layer $w\cdot v\equiv t+Q(w)$ if it exists. In particular every cross pair with $B_t$ has noninteger Q. Let $V$ be the affine difference span of $B_t$ modulo $2L$, of dimension d. All differences in the given part of A are orthogonal to V, by the mixed difference of the four Q values. Thus its parities are in an affine space of size at most $2^{16+r-d}$.

At odd k each t occurs equally on each parity and the product after summing is at most the claimed bound. At even k a t occurs on only half the parities at twice the rate. But on each possible parity there are two equally frequent lifts of $w\cdot u\bmod2$ and the common sine sign chooses at most one by testing just one $v\in B_t$. This cancels the factor two. Also on the B side, for each parity and each possible $w\cdot v\bmod1$ within $B_t$ use one site of A to force the lift. The density bound for $B_t$ gains an additional factor one half.

At irrational order fix a finite set of representatives of a spanning family in the affine image of B modulo $2L$. Equidistribution of $w\cdot u\bmod2$ in each parity of L holds uniformly. Except for finitely many endpoints, at each real t, the allowed parities of u in A lie on an affine space orthogonal to the span of the tests. This uses the same mixed difference applied to possible parity and lift values at t, even if a point with exactly that phase never occurs. One lift in two is available on A. The estimate holds for the whole mass product by equidistribution. In the finite case when the shift has no compatible layer, the whole mass product is controlled as well.

Test for sharper constants and extensions to different lattices. For arbitrary families of translates the main problem is to avoid paying once per pair of ambient translates.
## Irrational shifts give a much smaller constant

Both sides have the one-bit loss for an infinite-order character, so the first proof gives 1/4 instead of 1/2. There is a second gain. On each parity p in A and q in B take the closed support in the circle of length two of $w\cdot u + Q(w)$ and $w\cdot v$ respectively. For each fixed pair of parities subtract the two supports. The result lies in a fixed closed semicircle by the common sign. Consequently their projected supports modulo one have intersection of measure zero. A point common to two lifts requires an endpoint of the allowed semicircle. At such a point fixing the other lift restricts the first to one side locally, so the intersection cannot have positive measure. This works over the finite unions of parities. Write $a,b$ for the measures of the two projected unions in the circle of length one. Thus $a+b\le1$.

Let $d_B$ be the affine binary dimension on B. In the bound per parity and phase on A the measure a replaces the full one. In the trivial bound for B the measure b replaces the full one as each projected phase uses only one lift modulo two for each parity away from endpoints against a fixed test. The product in mass units is at most $(2^r/\Delta)ab/4\le 2^r/(16\Delta)$. Equality in the estimate should occur for complementary orthogonal parities and arc length half on each side.
## Breakthrough on irrational offsets

Consider two arbitrary subsets of $X\subset w+L_1$, $Y\subset L_2$ with $L_1,L_2$ commensurate full rational lattices. No integrality or order restrictions. Let $w$ be irrational in these lattices. Use an even lattice $K$ so divisible that all $L_i\subseteq 2K^*$ and $K\subseteq L_i$, $Q(K)$ even. Use the character table on $2K^*/K$ for the half pairing, of norm $N=\mathrm{covol}(K)/256$.

For a residue a on the first side take the phase support $S_a$ of $Q(w)+w\cdot u+Q(u)\bmod2$ for sites $w+u$ with u over a. On the other side take $T_b$ for $w\cdot v-Q(v)\bmod2$. Then $S_a-T_b-a\cdot b$ lies in one semicircle of length one. Supports with positive measure lie in arcs of length less than one. Take the shortest covering arcs with lengths $p_a,q_b$. The centers after the allowed rotation obey
$$
     \Re(z_a U_{ab} z'_b)\ \ge\ \sin(\pi(p_a+q_b)/2)\ \ge\ p_a+q_b
$$
where $U_{ab}=\exp(-\pi i a\cdot b)$, and $z,z'$ have modulus one. Indeed the full arc differences still fit since both endpoints of each support pass every test and the shorter arcs are convex in any containing semicircle. Evaluate on vectors with coordinates $\sqrt{p_a},\sqrt{q_b}$. Using AM-GM gives $2PQ\le N\sqrt{PQ}$ where $P=\sum p_a,Q=\sum q_b$. Actual mass products are bounded by $PQ/(4N^2)\le1/16$ by equidistribution. Thus the uniform irrational-shift bound works regardless of all denominators, even without assuming either side separately satisfies a sign. Apply directly to two rational groups of the endpoint theorem. Seek a sum over all groups at once.

Sharpness: take $L=\sqrt2(E_8\oplus E_8)$ with all Q and products even, covolume 256. Take $w$ close to $(\sqrt2 e_1,\sqrt2 e_1)$ of infinite order. Its distance to L exceeds $2-\epsilon$. Use phase intervals $[0,1/2-\epsilon]$ and $[1/2+\epsilon,1]$ for the two sets. The sign holds also internally, and small nonzero distances are excluded by the missing $2\epsilon$ at the endpoint below zero. Both masses approach $1/4$, giving product $1/16$. For positive sine use the full two half-length intervals in reverse order, keeping separation since distances are already above $\sqrt2$ across the parts.
## Multiple irrational groups by projections

For a fixed rational class i and residue a, let $A$ be the support of the joint phases in the torus of shifts (shrink periods to make the closure connected), of Haar measure w. For every other class j the character $\chi_{ij}$ cut out by the shift difference maps $A$ into an arc of fractional length $p_{ij}\le1/2$. Distinct classes give distinct characters. They form a torsion-free group. A useful bound on the ordered widths is
$$
      \#\{j:p_{ij}\le p\}\le C p/w .
$$
For small p sum these characters up to $c/p$ times. The widths are then at most c, so the Fourier coefficients of the support indicator are large at all sums. The sumset grows linearly by torsion-freeness and its size is at most $O(1/w)$ by Bessel. Near 1/2 use the first two harmonics, since $\cos\theta-\frac12\cos2\theta\ge1/2$ on the centered semicircle. This gives weak $\ell^1$ control on $w/p_{ij}$, and the same for the harmonic mean of this ratio over residues with weights w. The product mass bound gives $F_i F_j\le\ell_{ij}\ell_{ji}/16$ for these means. One difficulty remains: the abstract weak $\ell^1$ constraint permits $\ell_{ij}$ proportional to $1/j$ for all i and $F_i$ proportional to $1/i$, summing to arbitrarily large mass. The common character geometry must preclude it.
## Ordered characters solve the weak-sum issue

Order the finitely many irrational classes by an injective homomorphism of the torsion-free character group into the real line. For i,j at index distance d consider the d characters $\theta_k-\theta_i$ at indices from i up to but excluding j in that ordering. They are distinct modulo the subgroup generated by $\theta_j-\theta_i$, since differences strictly between its negative and positive value cannot be nonzero integer multiples of it. This is symmetric in i,j.

At one residue on i, disintegrate Haar along $\alpha=\theta_j-\theta_i$. On a fiber the d characters are distinct on $\ker\alpha$, by the quotient above. Each double occurs at most twice, since $2\beta\in\mathbb Z\alpha$ gives at most two classes modulo $\mathbb Z\alpha$ in a torsion-free group. Each of the d characters sends the support in the fiber to a semicircle by cross testing (the zero character is harmless). On any probability supported in a semicircle, the Fourier means $h_1,h_2$ satisfy
$$
          |h_1|^2+\tfrac12|h_2|^2\ge 1/6.
$$
Rotate to $\cos t\ge0$. Use $\cos2t\le2\cos t-1$ and minimize $x^2+(1-2x)_+^2/2$. Apply Bessel to the normalized indicator in the fiber, counting each first harmonic once and each second harmonic with multiplicity at most two. **Check the factor of two for overlap between first and second harmonic sums.** The direct bound gives at most 2 times inverse mass, so the resulting constant so far is 12. Improve this below or use it directly with a weaker numerical bound. Thus $w/p\le\min(1,C/d)$ on every such residue with $p$ its fractional width in the $\alpha$ direction. In particular
$$
              F_iF_j\le\tfrac1{16}\min(1,C^2/d^2).
$$
This bounds the total mass outside the largest class by less than $C/(4F_{\max})$ by integral comparison. It is also bounded by $C$ by including $F_{\max}$ in the pointwise minimum before summing. Therefore at total mass near sixteen and even with $C=12$ one large rational class is forced. Need check if the single irrational test on that class can be ruled out.
## Getting one group over 15.9

For a compact fiber of positive occupied fraction s, d distinct characters (one trivial) whose projections of this set lie in **shorter** than semicircles give $ds\le 11$. On each arc use
$$
      1\le(9/5)\cos x-(9/10)\cos 2x+(1/10)\cos 4x
$$
after centering. Indeed the surplus equals $\cos x(9-13\cos x+4\cos^3 x)/5$, nonnegative by monotonicity. On the d characters take Euclidean norms and use Bessel on the normalized indicators with repetition factors 1,2,4. The resulting constant is $(2+(9/10)\sqrt2)^2<11$.

If $d=2,3$ also $s\le2/3$ by any nonzero character. If $d\ge4$ then $s\le1/2$. For the last, an even or infinite order character suffices at once. Otherwise use two nontrivial characters not equal up to sign. If they generate different subgroups, one has nontrivial image on the kernel of the other, so $s\le(2/3)^2$ by conditioning. If the subgroups coincide, a mass above half on an odd cyclic group of order q requires both conditions to use exactly the same $(q+1)/2$ consecutive residues, up to multiplication by a unit. Such a unit must be $\pm1$ since the overlap with a translate by one falls by just one point.

Thus if $M=\max F_i>0$,
$$
  \sum F_j\le M+\min(11,\ 1.52/M).
$$
Indeed at rank distance d from this group use $\min(M,121/(16Md^2))$ and integral comparison, giving 11. Or use the additional caps just obtained. The sum of both tails of squared caps is at most $2(1+8/9+19/4+121/22)<16(1.52)$. At total $\ge15.996$, first $M\ge4.996$, then $M>15.9$. In particular under the complementary sign and with all rational squared distances integral, the unrestricted sharp bound follows using [the large integral subset](../anchor/large.pdf) and the [endpoint theorem](../endpoint.pdf). Irrational squared distances may otherwise be arbitrary within the bands.
