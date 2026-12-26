# Allowing vacancies

For a fixed translation lattice shared by all layers, the [earlier matching argument](../../local/fiber-vacancies.md) applies directly to the [14D line theorem](line14.md), the [continuous perturbation results](perturbations.md) and the [17D antipodal theorem](antipodal.md). Thus their sharp density ceilings persist after arbitrary deletions provided each layer retains strictly more than half of its sites. The fraction is the lower limiting fraction in expanding centered cubes using the same fiber coordinates throughout. Indeed for any two lattice cosets a shortest relative vector gives a bijection by translation, so more than half retained in each forces a retained pair realizing that vector. One can restore all sites and apply the original upper bound.

For independently rotated [full layer shapes](layers.md), or independently oriented [maximal bundles](cover13.md), the following weaker occupancy hypotheses suffice. Start with one template in each occupied fiber, requiring the template to be a packing internally. Its retained subset must have lower limiting fraction strictly greater than $K/(K+1)$ for the indicated $K$. Require the retained subsets together to be a packing at separation $\sqrt2$. No packing condition on the interlayer distances of the original templates is imposed.

| Template | Internal dimension $n$ | Squared covering bound $R^2$ | $K$ |
|---|---:|---:|---:|
|$E_8$|8|1|16|
|$B_{12}$|12|$3/2$|257|
|four common-frame $D_{13}$ copies|13|$7/4$|993|
|[eight arbitrary $D_{14}$ copies](../../local/maximal-checkerboard-bundles.md)|14|$7/4$|1397|
|$B_{15}$|15|$7/4$|1950|
|$B_{16}$|16|$3/2$|752|
|$B_{20}$|20|$7/4$|10419|

**Conclusion.** In each of the corresponding density theorems the sharp density ceiling remains unchanged, with the same external input in 20D. This statement concerns the top-level templates. It does not recursively apply different deletion thresholds at nested levels.

Two projected positions closer than $\sqrt{2-R^2}$ would force every retained site of the second layer to have a missing site of the first within internal distance $R$, by the covering theorem. Each missing site can serve at most $K$ retained sites. Indeed $K$ bounds the size of any set in a closed radius-$R$ ball in $\mathbb R^n$ at separation $\sqrt2$, as shown below. Both full templates have the same number density and uniform boundary estimates. Counting over large centered internal cubes enlarged by a fixed boundary strip, the missing sites would account for strictly less than $K/(K+1)$ of a layer but the second layer retained strictly more. This contradiction proves the original projected separation and the original upper bounds by the same cube count. All full examples still give attainment.

For the ball count, assume there are at least two sites. None lies at the center since $R^2<2$. The cosine between normalized radii of lengths $a,b$ is at most $(a^2+b^2-2)/(2ab)$, which increases in each argument up to $R$. Hence the normalized directions have mutual inner products at most $s=1-1/R^2$. The [rational checker](check_vacancies.py) lists the polynomials
$$
 f(t)=(t-s)(1+t)^e p(t)^2
$$
with $e\in\{0,1\}$ and the coefficients of $p$ in increasing order. It verifies nonnegative coefficients in the normalized Gegenbauer polynomials on $S^{n-1}$, with strictly positive constant coefficient $f_0$, and $\lfloor f(1)/f_0\rfloor=K$. By positive semidefiniteness of the spherical harmonic kernels, summing $f$ over all ordered pairs of $M$ directions gives at least $M^2 f_0$. Off-diagonal entries are nonpositive, giving $M^2 f_0\le M f(1)$ as required.
