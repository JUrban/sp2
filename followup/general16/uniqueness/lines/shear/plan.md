# The equality equations for a two-variable theta series

January 1, 23:36 UTC. [The contact-line paper](../README.md) shows that the hierarchy already makes an exact short patch incompatible with a false background. The unrestricted four-point question remains. Seek a global operation on the moment measures that detects arithmetic through the Fourier transform. Use the full moment matrix on pairs as needed, and keep track of which parts require it.

For stationary fourth-order data, include repetitions in the triangle measure $T(dx,dy)$ per center, so the first vector ranges over all sites from the origin. Cauchy between quadratic and linear counts should force its partial Fourier transform in $y$ to inherit null multipliers from the pair spectrum. At the even optimum this gives
$$
  e^{2\pi i|\xi|^2}\widehat T_y(x,\xi)=\widehat T_y(x,\xi),\qquad
  e^{2\pi i x\cdot y}T(x,y)=T(x,y).
$$
The second relation makes $\widehat T_y$ periodic in the fiber with period $x$. Their commutator should force $T$ invariant under $y\mapsto y+2x$ without assuming that any configuration exists. This also suggests bounds on the defect from this relation for arbitrary data.

For fixed $x$, the profile of $y$ can then be studied with theta functions and a marked coordinate in the direction of $x$. In the genuine models the other argument has periods twice every difference and the two-variable theta series need not have all integral changes of basis as symmetries. Decide whether all its low coefficients are nevertheless forced. Look for an identity with signs away from equality.

## The fixed-angle question at 23:38 UTC

A correction to the first expectation above. Even the nonlinear equality examples have triangle data invariant under **all** integral changes of basis. A doubled shear of the triangle measure supplies the point opposite a given edge, by transporting the diagonal. Positivity identifies that opposite with the edge in the single-mark kernel. Now swapping the marks gives a shear by the edge itself. On real reflection-invariant sets this just moves the chosen origin from the middle point to the preceding point.

Subtract the rotation-averaged Barnes–Wall triangle law. For $|x|^2=2m$ write the remaining theta series with variables $z,w$ coupling to $x\cdot y,|y|^2$. If this is nonzero choose the least $m$. Ellipticity in $z$ gives a nonzero Taylor coefficient of order $j\le2m$. The first such coefficient has weight $8+j$, period one at the first cusp, period two after inversion in $w$. The first cusp vanishes up to $q^{2m}$ by symmetry of the two edges. The inverted series begins at $q^2$ or later, from the spectrum and the fixed mean. Thus the product of the three transforms starts at $q^{2m+4}$, greater order than its weight allows. Check carefully the partial Fourier invariance and possible zero-frequency terms. If valid this gives the entire triangle law, distinguishing degree three from degree four by the missing contact parallelograms of a nonlinear optimum.

## Shorter proof and a pointwise strengthening at 23:40 UTC

Ellipticity is optional. For a fixed first squared length $2m$ let $2n$ be the first second length where any coefficient differs. The remaining products, after removing $y=\pm x$, are integers between $-m-n+2$ and $m+n-2$ by separation and antipodal symmetry. If $n\ge m-1$ there are fewer than $4n$ possibilities. Vandermonde gives a nonzero Taylor series of order $j<4n$, and for the least one the modular argument gives $2n+4\le(8+j)/2$, impossible.

Thus the whole law follows by choosing $m$ least and using symmetry. It even works at **each center individually** of every periodic even optimum. The spectrum of the translated comb has the right support by the band kernel. For a specified edge with $m=2,3$ the profile toward every other site is forced since $n\ge2$. For $m=4$, one entry at $n=2$ suffices, the number of common contacts. Those entries must vary even in Barnes–Wall by averaging, since $1710/121$ is not integral.

The two-variable application only needs power sums in the product variable. With a fixed first radius, the traces introduced by Gaussian differentiation involve those same power sums in lower degrees. In particular no classification of Jacobi forms is needed.
