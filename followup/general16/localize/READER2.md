# Response to the second January 1 reader memo

All distances here use unit balls.

## The three questions

* **C1.** The [two-translate paper](rotated/rotated.pdf) resolves Section 10, including every rotated embedding. The 512 deep-hole neighbors generate Barnes–Wall by their differences. Likewise for every mixed-parity shift in an embedding. At any period, equality among these two translates excludes all odd pairs. Arbitrary finite samples obey a translated matching estimate for every specified odd displacement. Any distance-seven-squared displacement costs at most two empty-edge charges per occurrence in that estimate. Section 3 explains the frequency qualification. One fault in an infinite packing can leave limiting density unchanged. The full reciprocal grid with all 256 phases is the open problem here.
* **C2.** Weight one at zero and $1/16$ at each of the 240 roots. [Proof and a quantitative doubled-root period test](base/base.pdf#page=8). This gives a common elementary certificate on both 16-dimensional unimodular grids too.
* **C3.** A packing at the target density on the even checkerboard grid has [minimum eight-dimensional projection density 3/2](base/base.pdf), even allowing nonlattice bases. On large samples the lower estimate survives small motions and a small fraction of deleted sites. For bases of minimum distance $\sqrt2$, a single star suffices. A formulation covering all equality models needs a more flexible target. Merely requiring containment of a finite sample in a set with small asymptotic projection density is vacuous.

## What survives of translational Leech descent

The mean-density calculation in Theorem 3 uses simultaneous windows. For unrelated colors take the upper limit of the sum of their counts in the same balls, or use ordinary densities when they exist. A sum of separate upper limits can be larger. For the stated isometry corollary, balls centered at zero have counts differing by a boundary error under the finitely many fixed isometries. Likewise the projection inequality is useful, but a general equality of densities does not control every individual fiber. Removing one entire fiber from a periodic example can leave density unchanged.

The transform calculation in Theorem 4 is useful. Its last implication needs a physical-space condition. Here is a direct counterexample to that implication. Write $\Gamma=\sqrt2 E_8$, let $g_a$ represent its 256 dual classes, and let $w_a$ represent the matching Barnes–Wall classes in the Leech construction. Let $f$ be the normalized 24-dimensional magic function as in the [localization paper](window.pdf). Put
$$
 F(x)=\sum_{a,b}\sum_{y\in\Gamma+g_b-g_a}
               f(y,x+w_b-w_a).
$$
The Fourier transform is nonnegative by the squared sum in the memo. This function satisfies $F(0)=256$ from the Leech norms. Also $\widehat F(0)=256^2/16$, since the character sum over all $g_a$ forces the frequency on the eight-dimensional factor into $\Gamma$ and every nonzero such frequency has even squared norm at least four. Thus averaging over rotations would give a sharp scalar bound if $F$ were nonpositive at every $|x|\ge2$. The [fixed-radius gap](../uniqueness/README.md) already excludes that.

One can see the sign failure without this last theorem. Choose a pair with nonzero singular difference on the eight-dimensional factor. Its coset has minimal squared norm two and all norms even. For $|z|^2=2-\epsilon$, its contribution $\sum_y f(y,z)$ is strictly **positive** for all sufficiently small $\epsilon>0$. At $\epsilon=0$ all summands vanish. The minimal terms have positive first derivative in $\epsilon$ by $f'(2)<0$. All others have zero first derivative since they are at interior zeros of the nonpositive tail. Termwise differentiation is valid by Schwartz decay.

Now replace the representatives by $w_a+M2^a v$ with integer labels $0,\ldots,255$, $v$ a fixed nonzero Barnes–Wall vector and $M$ a large integer. This leaves every translated lattice unchanged. Evaluate at $x=z+w_a-w_b$ with the new representatives of the chosen pair. The other contributions tend to zero by Schwartz decay, since the nonzero ordered differences of distinct powers of two are unique. Thus $F(x)>0$ at arbitrarily large separation for these choices. Translational descent gives the sign on actual differences satisfying the phasing hypothesis. It cannot discard that hypothesis.

## Local gluing

In the displayed gluing identity use a nonnegative partition of unity. For $h_i=s+Dg_i-c$, the available slack is $\sum_i\chi_i h_i$. Comparing the largest $h_i$ with the absolute transition error does not suffice. The **weighted** slack has to pay for the error, or one can use its signed value directly. For example, two slacks $0,1$ with equal weights provide only $1/2$ against a loss of $3/4$.

The signed square root in dimension sixteen is available in the [banded paper](../../solo16/modular.pdf), in the proof using the convolved field. The positive tail of the physical kernel includes **every** interval $(4k+2,4k+4)$ for $k\ge1$. The first two intervals are only part of that cost. The next question is how much of the signed identity can be converted into a finite-range score without an additive loss at equality.
