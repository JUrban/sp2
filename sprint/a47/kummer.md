# Radius 30, with no bound on vacancies, for the 26D Kummer packing

Use the [Kummer packing](../../constructions/kummer26/README.md) in the original coordinates and denote it by $X$. Its minimum separation is $r=\sqrt{32}$. Write $P$ for the eight-site period lattice, $H$ for the horizontal lattice, $U,V$ for the oblique periods and $v=\operatorname{covol}(P)/8$ for volume per site.

**Theorem.** Let $Y$ have minimum separation at least $r$. At each $p\in Y$, ask that the sites of $Y$ at distance **less than 30** from $p$ have distinct labels in $X$, with
$$
 |q-p-Q_p(a(q)-a(p))|\le\epsilon
$$
for some orthogonal $Q_p$. The labels and frame may change with $p$. There is **no lower bound on occupancy** of any set in the model. For a sufficiently small fixed $\epsilon>0$, uniformly for all such $Y$, all $T\ge1$ and all $y$,
$$
 v\#(Y\cap B_T(y))\le |B_T|+O(T^{25}).
$$
Thus the sharp upper center density is $2/h$. Periodic equality forces congruence with $X$.

This strengthens the [radius-32 criterion](../a10/patch.md). It uses the two rigidity properties and interior arguments of [Theorems 1](../a10/README.md) and [2](../a10/local.md) and the short-chart development argument of [Theorem 6](../a10/lattices.md). The new step handles unequal raw volumes at the different motif sites. In the fixed small chart we can guarantee a gain at each deficient site. If its labels determine the model, charge absent volume transfers to the corresponding missing neighbors. If the labels do not determine the model, many positions are missing, with enough total weight to pay for *every* negative transfer. The estimates use the [rational inequalities](check_kummer.py), runnable from the repository root with `venv/bin/python sprint/a47/check_kummer.py`. See [output](check_kummer.log).

## 1. The raw volumes and weights

Let $G_t$ denote the probability density of the isotropic Gaussian of standard deviation $t$, in the dimension indicated by its argument. Use $\sigma=1.8$. Choose $\phi$ to be $G_\sigma$ in 26 dimensions times a smooth radial factor between 0 and 1, equal to 1 up to radius 14.95, positive up to 14.99 and zero at and beyond 14.99. Define
$$
 M(y)=\sum_{a\in X}\phi(y-a),\qquad
 I_a=\int \frac{\phi(y-a)}{M(y)}\,dy,\qquad
 w(s)=v\int\phi(y)\phi(y-s)\,dy,\qquad w_*(s)=vG_{\sqrt2\sigma}(s).
$$
The denominator is bounded away from zero. Indeed $P$ has covering radius at most $\sqrt{128}$. Round the last two coordinates in its projected rectangular grid of sides $4,2h$, leaving squared error $\le4+h^2<16$. On the remaining horizontal translate of $H$, use its $4D_{24}$ sublattice, with coordinate rounding costing at most $24\cdot4$ and parity correction at most 16. The model $I_a$ sum to $8v$ over the eight types modulo $P$, by periodic integration.

Here are the quantitative facts used below. Their proofs follow in §§2–3. All decimals in the inequalities are exact.

1. $M\le1.10/v$, and $I_a\ge (1-\delta)v$ with $\delta=0.00018$.
2. For every $a$ and every subset of $X-a$, the sum of $w_*-w$ on that subset lies in $[0,0.000022]$.
3. For $J=12.95$ and any two types $i,j$, the sum $A_{ij}$ of $w(b-a)$ over type-$j$ positions $b$ within closed radius $J$ of a fixed type-$i$ site $a$ is greater than $0.00043$. In particular $A_{ij}=A_{ji}$.
4. Take any subset of the closed model **17**-ball at $a$ containing its center. Call it recognizing if every isometry mapping that subset into $X$ is itself a symmetry of $X$. If it is not recognizing, the missing positions $b$ in that ball have $\sum_b w(b-a)>0.00040$.

## 2. Fourier and overlap estimates

For the lattice $H$ put $\Theta(A)=\sum_{0\ne\xi\in H^*}\exp(-A|\xi|^2)$. The following bounds use only the finite code in [coordinates.py](../../constructions/kummer26/coordinates.py). For $t\ge1.7$,
$$
 \Theta(2\pi^2t^2)<0.14,\qquad \Theta(4\pi^2t^2)<0.000006. \tag{1}
$$
In fact $4\xi$ belongs to $D_{24}^*$ and so is integral or all half-odd. In the integral case its parity word has even weight and is orthogonal modulo two to the horizontal code since $2c\in H$ for every binary word $c$ of the code. There are just two possible words of weight two by checking repeated columns of the code. With $z_0,z_1,z_h$ denoting the sums of $e^{-A x^2/16}$ over even integers, odd integers and half-odd integers respectively, we thus have
$$
 \Theta(A)\le z_h^{24}+z_0^{24}-1+2z_0^{22}z_1^2+
 \sum_{k=4,6,\ldots,24}\binom{24}k z_0^{24-k}z_1^k.
$$

For the model define $C(A)=\sum_{0\ne\xi\in P^*}|8^{-1}\sum_i e^{2\pi\mathrm i\xi\cdot x_i}|e^{-A|\xi|^2}$ where the $x_i$ represent the eight types. Then
$$
 C(2\pi^2\sigma^2)<0.10,\qquad C(4\pi^2\sigma^2)<0.00015. \tag{2}
$$
Indeed, the horizontal part of $\xi$ belongs to $H^*$. Above each such frequency the final coordinates lie on a translate of the rectangular dual grid $(i/4,j/(2h))$. Its Gaussian sum is bounded by the value for the unshifted grid, by the nonnegative Fourier coefficients of a periodized Gaussian. For *zero* horizontal frequency the grid is unshifted, and the motif coefficient vanishes for $i+j$ odd, since the last two coordinates of types $k+4$ differ from those of type $k$ by $(-2,h)$. Thus with $u_i=e^{-A(i/4)^2}$ and $v_j=e^{-A(j/6.92)^2}$, using $6.9<2h<6.92$,
$$
 C(A)\le -1 +\sum_{i+j\ \mathrm{even}}u_i v_j+\Theta(A)\sum_{i,j}u_i v_j.
$$
The checker verifies (1) and (2) by rational upper sums with geometric tails and positive Taylor bounds for the exponential. Its bound on $\pi$ follows from the elementary arctangent identity with arguments $1/5,1/239$.

By Gaussian Fourier expansion, $v\sum_X G_\sigma(y-a)\le1.10$ and $\sum_{b\in X}w_*(b-a)\le1.00015$. These Fourier expansions follow by integrating over period cells, using the Fourier transform of the Gaussian, with absolute convergence. Write $\tau=1-\int\phi$. Integrating the Gaussian tail in polar coordinates gives
$$
 0\le \tau\le e^{-u}\sum_{j=0}^{12}u^j/j!<0.00001,
 \qquad u=14.95^2/(2\sigma^2).
$$
The tangent inequality $1/M\ge2v-v^2M$ gives $I_a/v\ge 2(1-\tau)-1.00015>1-\delta$. Also $0\le w_*-w\le 2v((G_\sigma-\phi)*G_\sigma)$ by expanding the convolution. Its sum over $X-a$ is at most $2(1.10)\tau$. This proves facts 1 and 2.

For any translate $H'$ of $H$ and $t\ge1.7$, write $d_H=\operatorname{covol}(H)$. The normalized mass $B(t)=d_H\sum_{x\in H'}G_{\sqrt2 t}(x)$ differs from one by at most $0.000006$ by (1). Its normalized second moment is
$$
 d_H\sum_{x\in H'} |x|^2 G_{\sqrt2t}(x)
 =48t^2 B(t)+2t^3 B'(t) <48.5t^2.
$$
Indeed differentiating its Fourier series gives $|2t^3B'(t)|\le 8t^2\Theta(2\pi^2t^2)/e$, by $xe^{-x}\le1/e$. Thus at fixed final displacement of squared length $b$ with arbitrary horizontal coset, the sum of $w_*$ inside the closed radius-$D$ ball is at least
$$
 \frac{6.9}{8\pi\sigma^2} e^{-b/(4\sigma^2)}
 \left(\frac{t}{\sigma}\right)^{24}
 \left(0.99999-\frac{48.5t^2}{D^2-b}\right) \tag{3}
$$
for $1.7\le t\le\sigma$, $b<D^2$, when the bracket is positive. Here $v/d_H=h$, and in the horizontal variables $G_{\sqrt2\sigma}\ge(t/\sigma)^{24}G_{\sqrt2 t}$. We used the second moment to subtract the tail beyond squared horizontal length $D^2-b$. Each type has a horizontal coset with $b\le 4+h^2<16$ by rounding its projected coordinates. At $D=12.95$ and $t=1.7$, (3) exceeds $0.00046$. Subtracting $0.000022$ proves fact 3.

## 3. Quantitative recognition

Use fact 1 of the [radius-32 proof](../a10/patch.md), excluding nonconstant three-term progressions among the eight types modulo $P$. It also implies that $P$ is the full translation group of $X$, by considering a point and both its translates by opposite periods. Thus every symmetry of $X$ permutes the cosets modulo $P$.

Take an isometry mapping a subset as in fact 4 into $X$, with orthogonal part $F$. For every $s\in P$ with $Fs\notin P$ at least one of $a\pm s$ must be absent, by the progression exclusion. We consider all ways this isometry can fail to be a symmetry.

* Suppose $FH\not\subset P$. The horizontal contacts generate $H$ by the [horizontal argument](../../constructions/kummer26/README.md#characters-nontrivial-on-the-horizontal-lattice), so there exists $g\in H$ of squared length 32 with $Fg\notin P$. Give horizontal periods $x$ weight $d_H G_{\sqrt2\sigma}(x)$. Let $B$ be the total weight of $x$ with $Fx\notin P$. The total of all weights is at least one by the Gaussian Fourier series at zero. Translating every period with $Fx\in P$ by $+g$ or $-g$ gives periods counted by $B$. Each translation is injective, and the average of the two weights is at least $e^{-32/(4\sigma^2)}$ times the original weight. Thus $B\ge c(1-B)$ with $c=e^{-32/(4\sigma^2)}$, giving $B>0.077$. The weight outside radius 17 is at most
  $$
  (2.4/\sigma)^{24}\exp\left[-\tfrac{17^2}4(\sigma^{-2}-2.4^{-2})\right](1+0.000006)<0.058,
  $$
  by comparison to the wider Gaussian and (1). At least half the remaining weight is missing by the opposite-pair condition. The corresponding missing $w_*$ mass exceeds $(0.077-0.058)\cdot0.084/2>0.00070$, since $h/(4\pi\sigma^2)>0.084$.
* Suppose $FH\subset P$ but $FU\notin P$. Use the opposite horizontal cosets $\pm(U+H)$. If $FU\in P$ but $FV\notin P$, use $\pm(U+V+H)$ instead. On the positive coset every opposite pair costs at least its $w_*$ weight. Its final squared displacement is 16 or $4h^2<48$. Formula (3) with $D=17$ and $t=\sigma$ gives missing $w_*$ mass above $0.00070$.
* Otherwise $FP\subset P$, so $FP=P$ by covolume. If every type occurs in the subset, its images represent eight distinct cosets, proving symmetry. An absent type costs at least $0.00043$ in $w$ by fact 3.

Subtracting at most $0.000022$ from the $w_*$ bounds proves fact 4.

## 4. An allocation inside the short chart

Use $I_p(Y)$ given by the same integral as $I_a$ with $Y$ in place of $X$, setting the integrand to zero outside the open support ball. Its integrands sum to at most one. All contributions to the denominator there come from the radius-30 chart. In the coordinates of the chosen chart of $p$ let $a$ be its model label, of type $i$, and let $m_p$ denote the sum of $w(b-a)$ over missing positions within closed radius 17. Then
$$
 I_p(Y)\ge I_i+0.8 v m_p-O(\epsilon), \tag{4}
$$
where $I_i$ is the model volume at type $i$. Indeed the actual denominator is bounded above by $M$ minus the missing terms plus $O(\epsilon)$ by smoothness and the packing bound. The tangent inequality at $M$ and $M\le1.10/v$ give the claimed coefficient since $1/1.10^2>0.8$.

Use in the model the antisymmetric transfer from the viewpoint of a type-$i$ site $a$ toward a type-$j$ site $b$,
$$
 b^0_{ab}=\frac{I_j-I_i}{8A_{ij}}w(b-a)\qquad (|b-a|\le J),
$$
zero beyond $J$. Their sum at $a$ is $v-I_i$, and their absolute values are at most $0.43 v w(b-a)$, since $\max I_i-\min I_i\le8\delta v$. They are invariant under all symmetries.

Call an actual site recognized if the labels of its chosen chart inside the closed model radius 17 form a recognizing subset. Use a transfer on an actual pair at distance at most $J+0.01$ if at least one end is recognized, reading the model formula in the chart of that end. In fact both charts give the same value in this case. Each sees the other's radius-17 labeled positions with room to spare since $J+0.01+17<30$. Were the label comparison to fail at arbitrarily small errors, reduce each center modulo $P$, take a constant subsequence of the relevant finite correspondences and pass to limiting orthogonal frames. The limiting isometry carries the recognizing subset into $X$, hence is a symmetry. It also agrees on the two endpoint labels, proving the comparison. The same compactness argument works if which positions lie in the recognizing subset varies, by passing to one subset first. The resulting rule on actual pairs is antisymmetric.

A recognized site receives all its transfers except those to missing positions. By (4) it has adjusted volume at least $v+0.37v m_p-O(\epsilon)$. At an unrecognized site every transfer received still belongs to the list in its own chart. The total possible negative contribution from this list has magnitude at most
$$
 \sum_j (I_i-I_j)_+/8\le I_i-(1-\delta)v.
$$
By fact 4 and (4) its adjusted volume exceeds $v+(0.8\cdot0.00040-\delta)v-O(\epsilon)$. Thus calling a site deficient if it lacks even one model position within radius 17, we obtain
$$
 I_p(Y)+\sum_q b^0_{pq}\ge v+\beta\mathbf1_{p\text{ deficient}}-O(\epsilon) \tag{5}
$$
for some fixed $\beta>0$. Indeed $w$ has a positive minimum on the closed 17-ball. Neither the size of the tolerance nor the constant in the final counting remainder is asserted numerically.

## 5. From the allocation to density

We give details of passing to the longer interior estimates since the radii of the rigidity identities need not be short. A full closed 17-ball is recognizing, by fact 4. For any prescribed large finite radius $T_0$ avoiding model distances there is a fixed $J_0$ such that a site with no deficiency within $J_0$ admits a full model chart of radius $T_0$ with error $\eta\to0$ as $\epsilon\to0$.

Indeed in an exact local limit the original charts hold on open radius 30 with all required closed 17-balls present in this region. Across a contact step the charts agree up to a symmetry, since $17+r<30$. Follow fixed model contact paths from each of the eight possible starting types to all positions within $T_0+24$. Such paths exist by [Theorem 2 §1](../a10/local.md). Choose $J_0$ larger by 30 than every distance reached on these paths. Development supplies all those model sites in the starting frame, with compatible short charts along the paths. No extra point within $T_0$ can occur since it is within $\sqrt{128}<12$ of a developed site, whose chart accounts for it. Local compactness and separation give the approximate statement just as in [Theorem 6](../a10/lattices.md). In this argument long charts can be taken to agree with the original labels up to symmetry on the inner radius 29, by recognition and the finite-correspondence comparison. In particular (5) uses the complete constant-transfer list in the long chart at any such center, since all its neighbors within transfer range are present.

Apply the interior argument of [Theorem 2 §§5–6](../a10/local.md) to the present smooth raw volumes. They are smooth near a full model neighborhood by the positive denominator and their sum on each perturbed period cell is its covolume by the covering margin. Thus the same first-variation transfer identity applies. Its supports, the finite contact formulas and all overlap radii are fixed before choosing $T_0$ sufficiently large. Call the sites with no deficiency within $J_0$ safe. Use first-order transfers only between safe sites, evaluated as squared contact openings in their long charts. They are antisymmetric by recognition on the overlaps and cost $O(\eta)$ per site. Record the fitting errors $e_p$ and incident openings $S_p$ from the long charts as in Theorem 2, zero off safe sites. On sites with every site within $2T_0$ safe, called good, both the Taylor estimate (7) and the fitting estimate (8) of that theorem apply unchanged. The constant transfers exactly correct the model volume and have zero variation in these charts.

Every site failing goodness is within $2T_0+J_0$ of a deficient one. In a ball of radius $T$ write $N,N_b,N_d$ for all, non-good and deficient counts, $E=\sum e_p$, $S=\sum_{\rm good} S_p$. The bounded ranges and separation give
$$
 N_b\le C N_d+O(T^{25}),\qquad
 E\le C(S+\eta N_b)+O(T^{25})
$$
after absorbing $O(\eta E)$ as in Theorem 2. Summing (5) on non-good sites and the Taylor estimate on good sites gives total adjusted volume at least
$$
 Nv+\lambda S+\beta N_d-C(\epsilon+\eta)(E+N_b)
 \ge Nv+c(S+E+N_b)-O(T^{25})
$$
for fixed positive $\lambda,c$ and sufficiently small $\epsilon$. The transfers cancel up to the boundary and the raw integrands sum to at most one. This proves the theorem, including the stability term. For periodic equality all charts can be chosen periodically, forcing no non-good sites and all fitting errors zero. Exact full patches propagate by the connected model contact graph and overlapping affine bases as in Theorem 2, giving congruence.
