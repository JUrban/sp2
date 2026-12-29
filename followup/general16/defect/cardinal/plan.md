# Can we match two arbitrary copies of Barnes–Wall?

29 December, 09:26 UTC. An intermediate target for the general [finite replacement problem](../../replace/README.md).

Let $L,L'$ be arbitrary isometric copies of Barnes–Wall. A perfect matching along edges of length **strictly below two** would prove sharpness for any union of subsets from the two copies with no assumptions on cross distances except the packing condition. The full problem would follow from a matching of every finite subset of any packing into one fixed copy. The two-copy problem is a useful calibration because it has exact mass balance on both sides, even in unrelated orientations.

## Candidate kernel

Write $F$ for the [modular kernel](../color/README.md) normalized to $F(0)=1/16$, and $K$ for the signed-transform kernel of the [visible frequencies paper](../../visible/README.md). Then
$$
 C(x)=\widehat F(x/\sqrt2)-K(x)/(24\pi)
$$
appears to be the desired signed function. It has $C(0)=1$, $\widehat C(0)=16$, $C(x)\le0$ at distance at least two with equality exactly at the even squares, and $\widehat C$ vanishes at all integral squared lengths starting at two. For the sign use $(1-u)N_-(u)/u^4\le1/6$ by the explicit power series. At integer frequencies the zeros can now be simple. Check every sign and scaling, including the derivative at contact.

Consequently $C(x-y)$ on the two copies has every row and column summing to one. The entries may be negative. A direct variance argument after averaging over translations would need more than two-point data. Two possible ways forward are a matrix contraction before averaging, or replacing the negative part by a sum of short alternating paths. For a negative pair $x,y$ try $x,y',x',y$ along conflicts in the two copies. Add mass on $x,y$ and $x',y'$ and subtract it on $x,y'$ and $x',y$. Only the two edges where mass is lost need a capacity bound. Long negative edges would require correspondingly longer paths. Test small rotations and deep-hole translations first.

No analogous doubly stochastic property is assumed for an arbitrary packing. The one-sided property holds against a full reference in every position and orientation.
