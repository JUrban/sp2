# Can the explicit radius six be made tolerant?

31 December, 05:44 UTC. There seems to be a route. The obstruction is an invariant law on defects with **infinite mass**. All of the following needs careful checking. Use the same unit balls, $s=|\xi|^2$. A reference means one of the classified equality packings with all squared separations even. They are periodic, even about each site, with a uniform lower bound on frequency spacing. Use the earlier [radius-six theorem for limits](../packets/README.md) and its wave notation, the [aperture estimates](../../aperture/aperture.pdf), the [modular paper](../../../solo16/modular.pdf) and the [site symmetry statement](../../reflection/README.md) (locate the exact proof).

## Desired conclusion

For some $\epsilon>0$ the sharp bound holds when the limiting diffraction on $s<36$ lies within $\epsilon$ in squared length of the integers. More strongly hope to prove
$$
   16\rho + c\int b \ \le\ 1+C\int\phi\,d\alpha
$$
for all stationary packing laws, with $\alpha$ the raw diffraction, $\phi$ continuous nonnegative compactly supported **inside** the open gaps $s<36$, $s\not\in\mathbb Z$. Here $b$ is the aperture distance of the radius twenty neighborhood from the references. The error on the right would then exactly capture a fixed finite set of annuli. This is a linear stability bound, stronger than sequential continuity at exact spectral restriction.

## Extracting a singular law

Assume counterexamples, exhausting the forbidden open set, error charge tending to infinity and $c$ tending to zero. Stationary laws tend to mixtures of references by the sharp radius-six theorem, so $D=\int b\to0$. Divide the laws by $D$. Away from references they have a vaguely convergent subsequence (use the continuous positive local gauge $b$ averaged with a strictly positive weight). The limiting invariant measure $m$ on the complement of references integrates $b$ with mass at most one. **Nonzero** by the local aperture estimate, which forces a positive fraction of $D$ into regions a fixed distance from any good fit. Off-integer filters below six vanish in $L^2(m)$ by construction. The limiting spectrum of the comb is supported, *distributionally*, on the integer spheres there. Its low frequency smoothing is 1 after normalization $n=16\mu$, by boundedness and closeness to references. At any positive sphere the Helmholtz residual vanishes on all references, hence is in $L^2(m)$ by the local comparison. The residual must be zero by distributional support and unitarity, ruling out derivatives on the spheres. Check carefully the derivation of the exact equations. The aperture estimate gives $L^1\cap L^2$ for every localized Lipschitz comparison vanishing on all references, including Schwartz tails. No invariant finite nonzero sublaw exists, since low frequency density one and the radius-six theorem would put it on references.

## Far apart views on opposite sides

Use $f=f_2$ for the comb field at squared frequency two. In this law the bracket denotes unnormalized integration at sites with $n$. Define
$$
 D_R=\left[ {\rm avg}_{|y|=R} |f(x+y)-f(x-y)|^2\right].
$$
The integrand is zero in every reference by inversion at the root $x$. It has a finite integral for each radius by aperture comparison. It is a radial polynomial or analytic multiplier on $f^2$ with variable $L=-\Delta/(4\pi^2)$ and multiplier $2(\Omega(R\sqrt L)-\Omega(R\sqrt{8-L}))$. Interpolate on $0,\ldots,8$ as in the radius-six paper. Interpolated polynomial in $1-L/4$ is odd, hence its evaluation at a site is a combination of $|F_{2,d}|^2$ at odd $d$, all zero at reference sites. The remainder is a smooth radial multiplier $Q$, compactly cut off before nine, zero at all integers. Therefore $Q*n=0$, and the integral $[Q*f^2]$ is zero by moving the convolution from $f^2$ to $n$.

This last move requires a **flux argument**. The commutator is a divergence by interpolation along the segment joining the two points in the convolution. Smooth the primitive at frequencies near zero. It has zero mean at each reference by inversion symmetry (vector odd), hence the smoothing vanishes identically there. It therefore belongs to $L^1(m)$ and its divergence has integral zero by stationarity. This works more generally for products of even fields at reference sites with a radial filter moved between them, whenever their difference has a convergent integral after the low smoothing.

In particular $\limsup D_R\le 16 E/4320$, where
$$
 E=\sum b_d [|F_{2,d}-4320\,1_{d=0}|^2].
$$
Use the difference of the two degree seven interpolants $P,Q$ from the earlier proof. Average over a large ball of $y$ and take a joint limit of $X,X-y,X+y$, locally finite in the first factor, applying Fatou to the site test. The two remote configurations are references, because the ball mean of the integrable gauge tends to zero locally in $m$ by the mean ergodic theorem with no finite invariant sublaw. The joint measure is invariant by common translations and also by opposite translations of the last two configurations alone.

Along the latter action, orthogonality turns the bound just proved into an integral of squared discrepancies between individual plane waves on the two remote first spheres. Their directions and moduli must be identical, since their mismatch is invariant and could not have finite site integral unless zero. Thus we get a fixed angular design (conditional on the directions) of frequencies $k$ with weights $m_k$ of sum 4320 and unit eigenmarks $z_{2k}$ satisfying
$$
   \sum m_k[|1-z_{2k}|^2]\ \le\ 16 E/4320.
$$
The eigenmarks come from the relative phases of the two remote fields. The **common translation** moves the phases at precisely $2k$. By disintegration over the ordered list of $k$ and their weights, assumed constant within a component, carry out the rest within each such component. Ensure the angular error bound is used after integration if needed. No atom assumption about the spectrum of the singular law.
