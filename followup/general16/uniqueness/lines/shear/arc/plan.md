# A finite Gaussian arc for each angular measurement

January 1, 23:52 UTC. The [triangle law](../README.md) uses vanishing orders. Seek an operator that gives the same information with a bound in mean square at arbitrary marks. An important test is whether one can control first variations of all shell populations about the contact shell. Need estimates linear in the defect of [the contact-line argument](../../README.md).

For a harmonic polynomial of even degree $j<4n$ use Gaussian integrals along the straight segment from $(-1+i)/2$ to $(1+i)/2$. Its image under inversion can be straightened to the horizontal segment from $1+i$ to $-1+i$. In the physical variable this extracts coefficients at squared radii $2m$ and on the Fourier side it extracts coefficients at integral squared radii. Use the kernel of weight $-6-j$
$$
           (b+c)^{2n-1-j/2}/(a^{2n}bc)
$$
where $a,b,c$ are the fourth powers of the three theta constants. The dual pole has order only one. The physical values vanish beyond $2n$ with nonzero value there, while the Fourier transform vanishes at every squared frequency from two on. Both functions decay as Gaussians. In odd degrees a period-one shift and a conjugated period-two shift generate a word acting as minus identity. Split the telescoping sum into terms vanishing on the physical and the dual shells respectively.

For an arbitrary translation-invariant moment functional with fourth-order positivity, if a smooth linear count is small in mean square, it is small in mean square even at two marks in prescribed bounded regions. With counts $U,V$ on two sets of diameter less than two and a linear count $F$, Cauchy on $UF$ and $VF$ gives an upper bound by the mean square of $F$, since both $U,V$ are idempotent and $1-U,1-V$ likewise. Use elementary Sobolev bounds to move the observation point to a specified center while preserving the number of variables. Apply with the new Fourier multipliers. With two marks take a positive kernel on further linear counts as well.

Try for variance $O(D)$ at two marks for all harmonics through degree seven on any fixed shell, and for all projected bin counts including their perpendicular first moments for a short marked edge. For the latter, higher harmonics at a shell may be expressed via lower shells by the same arc. This offers a way to control the average effects of a small angle of bending by $o(D)$, crucial for infinitesimal sharpness.

## Infinitesimal variation via one low-frequency probe, 23:54 UTC

Potential key step. Take improving fourth-order laws near the even shells with $D\to0$. Normalize signed squared-length errors by $D$ and pass to limits. Write $A(x)$ for the resulting radial pair error and $Z(x,y)$ for the signed error on side $x-y$ of a triangle rooted at zero, including coincidences. The rotation-averaged pair measure at the limit is $\eta$ of Barnes–Wall.

* A signed mark in $Z$ is orthogonal to any spectral-null linear count in the limit. The squared mark costs $o(D)$ and the linear null count costs $O(D)$. This gives Fourier support of $Z$ on $|\xi+\zeta|^2=0,2,3,\ldots$, with the origin frequency accounted for separately by $\rho_0 A$. There are no normal derivatives.
* The simultaneous angular projections in degrees zero and two of $Z$ coincide with those of $A\otimes\eta+\eta\otimes A$. This is the parallelogram identity for the first variation. At each root replace $x$ by its near opposite and average, which cancels the dot-product error to first order. Control the bend against odd moments in $y$ of degrees one and three using the two-mark estimate. This only uses a few harmonics even at large radii.
* Fourier transformation preserves these two projected identities. Localize $|\zeta|$ near zero and $|\xi|^2$ near a gap of the allowed spectrum. Radial projection forces $\widehat A$ to vanish on the gap. Over the origin the product identity forces $\widehat A$ to be just a Laplacian of the point mass. Subtract the matching multiple of $|x|^2\eta$. Over any other allowed shell $s$ multiply by
$$
     (|\xi|^2+|\zeta|^2-s)^2 - 4 (\xi\cdot\zeta)^2.
$$
This kills $\widehat Z$ there. Only angular degrees zero and two are used, so $ (|\xi|^2-s)^2 \widehat A=0$ after subtraction. The [mixed interpolation theorem](../../../../defect/interpolate/full/README.md) should now force $A=0$ after subtraction. Thus the first variation in **every** shell mean is just dilation.

Need to justify the conclusions for positive order-four data without actual configurations. Also need to prevent a sequence dominated by absolute errors that have zero signed first variation. The contact inequality and a suitable coercivity test must dispose of that case.

## Details to carry through

Take any sequence with first defect $D>0$ tending to zero and integrated squared error $o(D)$ on each bounded ball. This weaker hypothesis allows exceptional sites and pairs. The price is at the level of measures, so all signs are per edge before summing. The two harmonic projections of $Z$ require only scalar and quadratic evaluations at fixed second radii plus odd degrees. Detect a missing opposite in the first shell of any radius by an odd polynomial with double zeros at all interior integers and zero slope at the two extreme products. Use the conditional contact tensor to improve the bending mean square from $O(D)$ to $o(D)$.

At density at least the reference, the signed variation must vanish on all shells by the pair kernel. The contact deficit is $o(D)$ by the reversed kernel, and consequently all the absolute defect must concentrate in balanced deviations of the two signs. This would give an inequality with arbitrarily small linear error plus a finite sum of squares. It leaves the possibility of balanced deviations without a second-order argument.
