# Can the explicit radius six be made tolerant?

31 December, 05:44 UTC. There seems to be a route. The obstruction is an invariant law on defects with **infinite mass**. All of the following needs careful checking. Use the same unit balls, $s=|\xi|^2$. A reference means one of the classified equality packings with all squared separations even. They are periodic, even about each site, with a uniform lower bound on frequency spacing. Use the earlier [radius-six theorem for limits](../packets/README.md) and its wave notation, the [aperture estimates](../../aperture/aperture.pdf), the [modular paper](../../../solo16/modular.pdf) and the [symmetry statement in Theorem 4](../../../solo16/modular.pdf).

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
## Splitting off an exact periodic reference

Let $H$ be generated by $k$, so $4k\cdot l$ are integers and $2H$ has covering radius below $\sqrt8$ by the design and saturation through ten on either remote model. For any $h\in2H$ multiply eigenmarks to obtain marks $z_h$ of finite squared error at sites. Relations are exact since errors for a mark at zero frequency are invariant. Thus the spectrum of the comb **modulo fields in $L^2(m)$** is periodic under $2H$. On a bounded open ball in frequency space, smoothing the error $\delta_h=(1-z_h)n$ gives $L^2$ fields by separation. The spectrum of $n$ on this ball, away from those spheres allowed by shifting the low region by $h$, is that of $\delta_h$. Every $\xi$ has a translate $\eta$ with $|\eta|<\sqrt8$. Then $|\eta\pm 2k|<2\sqrt8<6$ for each $k$. If all such translated squared frequencies are integral then $4\eta\cdot k\in\mathbb Z$ so $\xi\in(4H)^*$. Cover each fixed frequency ball by finitely many of the shifted low regions, taking the complement of the intersection of allowed sets (not just closed subballs of this complement). Bound the norm of the off-grid spectrum by the sum of the finitely many $L^2$ error bounds. By exhaustion this gives an $L^2$ component up to the discrete grid itself.

The remaining bounded fields, modulo $L^2$, are supported on the discrete grid. With the smooth cutoff fixed, the $L^2$ piece need not be uniformly bounded, but a field supported on a finite set is an exponential polynomial, and polynomial growth is impossible for a bounded field plus an orbit in $L^2(m)$ with bounded spatial mean square along a subsequence. Thus the rest is periodic. Equivalently project by lattice averages. For a countable dense family of filters, shifts along the common periods admit a subsequence on which the $L^2$ pieces vanish in the orbit, and $b$ vanishes as well. This gives a covariant reference $R$ with $n-R$ an $L^2$ field under all compact Fourier smoothings. Here and below $R$ used as a comb is normalized by 16. The reference also obeys $z_{2k}R=R$. Derive $L^2$ **physical** closeness to $R$ using separation and finitely many filtered observables on bounded patches (derivative estimates, or a sum with all Schwartz filters using polynomial growth of the shifted bounds). We need squared distances of matched sites from reference sites to be integrable, unmatched sites of finite total measure.

## Centered identities

Define $\delta=n-R$ and its positive spectral measure by the $L^2(m)$ isometry. It is supported on the allowed spheres below six. A crucial assertion for radial Schwartz symbols $U$ vanishing on all visible reference peaks is
$$
     [U(D)n]=\int U\,d\sigma_\delta .
$$
Here the bracket on the left integrates the field $U(D)n$ at the sites of $n$. In expanding the quadratic integral, the only missing cross term is the integral at $R$ sites of $U(D)\delta$. It vanishes. Match sites near $R$ sites, calling their displacements $u(p)$, zero at missing sites. The missing sites and extra sites are integrable, as is the Taylor remainder of second order in $u$, hence their terms can be moved onto $R$ by stationarity. Both $U(D)R$ and its derivatives vanish. In the linear term for a pair of sites with difference $v$, the radial gradient gives a coefficient times $v\cdot u(q)$. Subtract $v\cdot u(p)$ by symmetry. Then $v\cdot(u(q)-u(p))$ is integrable since the squared distance error is integrable by the aperture comparison with a nearby reference, and $|u|^2$ integrable. Its integral is zero by truncating the scalar $u\cdot v$ near zero, since sites with both directions $\pm v$ in the reference give equal marginals. Check polynomial bounds in $v$, or exploit uniform integrality and the fact that squared lengths are within $O(|v|\epsilon)$ of an even integer for matched sites with small displacements. The integral equality needs a separate justification of the passage from compact smoothings to quadratic integrals on sites.

For $M_1=\int f_1^2$ and $\Delta M=[f_2-4320]$ (equivalently an integral of $f_2^2-4320$ after low smoothing), the Gram calculation with the commutator trick gives
$$
 E=-4320\,\Delta M+540 S,\qquad
 |S-(2/9)4320\,M_1|\le\sqrt{174M_1 E}.
$$
The two modular tests now read $\Delta M-120M_1\ge-D_\infty$, $M_1/2\le5D_\infty/1536$. Use for the first a high frequency remainder subtracting the low interpolated values, for the second subtract the zero value and the part on $S_1$. Thus $E\le80\cdot4320D_\infty$. The shifted inequality on $\delta$ uses the same $U,V$ as before, and the same bound on weighted marked errors from the opposite views. The directions are now exact designs, with no diffuse loss. The estimates force $D_\infty=0$ and all comb frequencies integral in the sense required by the aperture zero lemma. Hence the singular law cannot exist.
## First audit at 05:46

The finite invariant part of $m$ needs care. Exact low frequency constancy **alone** allows components with density below $1/16$, including the empty packing. The local deficit $\ell=1-\tau*n$ is constant along each orbit in the limiting measure and integrable. Each level $|\ell|\ge\delta$ gives a finite invariant sublaw, so $\ell\ge0$ by the sharp radius-six theorem applied to restrictions. To see it vanishes use a large fixed cutoff $m_H(X)$ which is one near the bad set and zero away from a larger neighborhood, with gradient $O(1/H)$ in translations. The aperture decomposition $\ell=\tau*a+\operatorname{div} V+\tau*e$ has first term nonnegative, mean $|V|$ bounded by $C D$, and error $e$ supported in a fixed enlargement of the bad set, of size $O(D)$ in mean. Therefore $(1-m_H)\ell$ has integral at least $-C D/H$ on the probability laws. Pass $m_H\ell$ to the vague limit. Let $H$ tend to infinity. Check that bad sites exist on almost every orbit of a low-density component or take the threshold down to zero as well. This addresses loss of mass at the deleted compact set of references.
