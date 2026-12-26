# Limit of separate pyramid scores

Consider the [global inequality](GLOBAL.md), with coefficient $B$. The upper limit $4(\sqrt2-1)/9$ there applies to every proof of the inequality. A stronger obstruction applies to the particular strategy of checking each four-site pyramid score separately. That strategy necessarily requires
$$
 B\le \frac{8(\sqrt3-3/2)}{30-18\sqrt3+3\pi/(2(\sqrt2-1))}
 =0.18200422\ldots .
$$

Indeed take a regular tetrahedron of side $2h$ as the only four sites, $h$ slightly above one. Join it to an apex at distance $\sqrt2$ from each vertex. Write $a=\sqrt{3/2}\,h$ for the circumradius of the base and $b=\sqrt{2-a^2}$ for the height of the apex above the base center. The tetrahedron lies in the range of the four-site rule. The pyramid's score is
$$
 V-(8+24B)S+2B wM,\qquad w=\left(\frac{\sqrt2-h}{\sqrt2-1}\right)^3 .
$$
Here $V$ is its volume, $S$ is the sum of normalized solid angles at the four base sites, and $M$ is the sum of normalized transverse angles along the six base edges. This is just the flag score in [the proof](GLOBAL.md) summed over orders. In the circumcentric subdivision the flags containing a given base vertex cover its solid angle, since the excluded simplices lie a positive distance from that vertex. The flags containing a given base edge similarly cover its directions transverse to the edge, with the factor two from the two orders of its endpoints. At $h=1$ all flags are reference flags and the score is zero. We calculate its right derivative there.

Let $E$ be the interior dihedral angle between two side facets and $F$ the angle between a side and the base. Put
$$
 z=\frac a{\sqrt{a^2+9b^2}}=\frac h{\sqrt{12-8h^2}}.
$$
The inward unit normals of the sides have vertical component $-z$, from the inradius $a/3$ of the base. Their horizontal components have normalized mutual dots $-1/3$. Thus
$$
 E=\arccos((1-4z^2)/3),\qquad F=\arccos z .
$$
At $h=1$ we have $z=1/2$, $z'=3/2$, $E=\pi/2$, $F=\pi/3$, $E'=2$ and $F'=-\sqrt3$.

Use the elementary angular identities from [Li's regular case][regular]. A base edge has three containing facets, with angles $E,F,F$. The fraction pointing into all three is $(E+2F)/(4\pi)-1/4$. For all five facets, the sum of the five vertex fractions is $(6E+4F)/(4\pi)-1$. To check the identities, pair each direction with its antipode and count the pairs of inward-pointed facets. For three facets the count across both directions is 1 plus twice the count of inward triples. For five it is 4 plus twice the count of inward quadruples, as neither direction can point inward on all five. Each pair of facets individually contributes an angular fraction given by its angle over $2\pi$.

It follows that $M=1/4$ at $h=1$ and $M'=3(1-\sqrt3)/\pi$. To compute $S'$ subtract the apex contribution. A standard Gaussian direction points inward at the apex just if its four components on the inward normals are positive. They have unit variances and common correlation $t=-\cos E$. At $h=1$, $t=0$ and $t'=2$. At zero correlation the derivative in $t$ of the joint Gaussian density is the independent density times $\sum_{i<j}u_i u_j$. Integrating one such product over the positive orthant yields $(1/\sqrt{2\pi})^2(1/2)^2=1/(8\pi)$. Differentiation under the integral holds by a Gaussian bound times a quadratic polynomial for $t$ near zero. Therefore the derivative in $h$ of the apex fraction is $2\cdot6/(8\pi)$. This gives
$$
 S'=\frac{6E'+4F'}{4\pi}-\frac{3}{2\pi}
 =\frac{3/2-\sqrt3}{\pi}.
$$
Finally $V$ is proportional to $h^3b$, so $V'=0$. Inserting these derivatives and $w'=-3/(\sqrt2-1)$ into the condition of a nonnegative derivative of the score gives the displayed upper limit. The denominator is positive, as follows already from $\sqrt3<7/4$, $\sqrt2<3/2$ and $\pi>3$.

This obstruction allows gains from considering several pyramids together or from changing the score.

[regular]: https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D4/latex/sections/cells.tex
