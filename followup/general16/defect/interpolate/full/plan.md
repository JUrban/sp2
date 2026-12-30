# Can we reconstruct every radial Schwartz function?

December 30, 04:35 UTC. Seek the mixed rule from the [Gaussian formula](../pole.pdf). Physical data at squared radii $2n$ with $n\ge1$. Reciprocal data and first derivatives in squared radius at $n\ge2$. The value at physical square two should parameterize the freedom to add the original modular function when the other data vanish. Check the generating kernels on Gaussians first. An early concern about a pole at $H=-4$ came from treating $M$ as divergent there. It has finite limit and the square root is resolved by the modular parameter. No null space argument from that.

Take the complex Gaussian with Fourier side $E_z(s)=e^{\pi i s z}$, $\Im z>0$. The normalized seed for the **unnormalized** interpolant is
\[
  D_z J(w) \frac{B_w-B_z}{h_w-h_z},
 \quad D_z=abc^2/(4\pi),\quad B_z=-2-(a+b)\ell/c
\]
where the $a,b,c$ in $D_z$ are evaluated at $z$. Continue the Fourier integral from the imaginary ray. On crossing $\Re(\gamma z)=0$ add a Gaussian residue with the factor $4\sin^2(\pi s)$. For $\gamma$ in the subgroup with even upper right entry, put $\ell(\gamma z)=\sigma\ell(z)+2\pi i n$. The residue of the seed at $w=\gamma z$ should be $n/(2\pi(c_\gamma z+d_\gamma)^8)$. The crossing edges are locally finite. In a domain where $1+|z|+1/\Im z\le T$ only polynomially many can separate a point from $i$, and their matrix entries are polynomial as well. This should give analytic continuation on the entire upper half-plane.

The principal integral should also have polynomial growth in every Schwartz seminorm. With $r=|h_z|$, $x=h(iy)$, one has $|D_z|\ll T^N\min(r,1/r)$, $|D_z B_z|\ll T^N\min(\sqrt r,1/r)$ and $|\log r|\ll T^N$. Near the possible pole use $\log(x/r)$ as variable on $[-1,1]$ and subtract the numerator at zero. At tiny heights the cost $\sqrt{rx}/(r+x)$ is enough for all seminorms. At large heights subtract the two cusp terms. The identity $\Psi=D_z\psi-D_zB_z/(abc)+(h_z/x)\Psi$ lets one handle the growing exponential separately before estimating the term on the right. After the second subtraction use decay above heights of order $1+|\log r|$.

At the cusp zero the interpolant is periodic in $-1/z$ with weight eight from the analytic extension at $H=0$ and has a power series starting at $e^{-2\pi i/z}$. At infinity the correction is a linear function of $z$ with periodic coefficients starting at $e^{2\pi i z}$ by the pole calculation. Analytic continuation and polynomial growth should give the expansion on every Gaussian, with coefficients of polynomial Schwartz growth. Extend by density, verify the cardinal identities and describe the omitted low-order conditions.
