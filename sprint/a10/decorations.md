# Local density control from one rigid periodic subset

**Theorem 4.** Let $X$ be a periodic packing of minimum distance $r$
containing a full-dimensional periodic subset $Z$ of the same minimum
distance. Suppose only $Z$ has
[properties 1 and 2](README.md#two-properties-of-the-reference-framework).
Then for some finite $L$ and some $\epsilon>0$, any packing $Y$ at
minimum distance $r$ satisfying [the local condition (2)](local.md)
with reference **$X$** satisfies
$$
 V\#(Y\cap B_T(y))\le |B_T|+O(T^{n-1}),
$$
where $V$ is the volume per point of $X$. The bound is attained by $X$.
It requires neither an identified copy of $Z$ in the competitor nor any
constraint on which sites may be vacant. There is no rigidity claim for
the extra sites $X\setminus Z$.

For example, one can take for $Z$ just one translate of a root lattice
$D_n$, $n\ge3$, in any periodic packing containing it at contact
scale. The other points need not inherit that lattice's periods.
When applied to the [Witt core below](#an-11d-example-with-a-free-slide),
the result allows a full extra coset with no contacts at all to the
rigid core. Although this implies the counting part of
[Theorem 3](unions.md), that theorem also covers periodic equality when
there are several separated components.

## Proof

Use [Theorem 2](local.md) and its notation for recognizing complete
patches of $X$. Let $P$ be a common period lattice of $X,Z$, obtained
by intersection as in Theorem 3. Write $m,s$ for their respective point
counts modulo $P$, so the volume per point of $Z$ is $V_Z=mV/s$.
Use all the images of the entire construction by symmetries of $X$
modulo $P$, averaging uniformly. We describe first one version.

### Redistributing the volumes of the subset

Fix an integer $M>2n+2$. There are real coefficients $a_{xz}$,
$x\in X,\ z\in Z$, periodic for $P$, of fixed finite range $J$,
such that
$$
 \sum_{x\in X} a_{xz}=1,\qquad
 \sum_{z\in Z} a_{xz} f(z)=\frac{s}{m} f(x)
 \quad\text{for all polynomials of degree at most }M. \tag{11}
$$
Indeed, for each representative $x$ and each of the $s$ cosets of
$P$ in $Z$, interpolate at $x$ from a grid of $M+1$ successive points
in each lattice direction in that coset. Tensor-product Lagrange
interpolation is exact for these polynomials. Give each such list
the factor $1/m$ and extend periodically. At a fixed $z$ each of
the $m$ types of $x$ contributes a total of $1/m$ by exactness for
constants. Increase $J$ to bound the diameter of the motif of $X$
and the covering radii of $Z,X$. The $a_{xz}$ may have either sign.

In the complete model, assign to $x$ the following integrand for
the raw volume, given by
$$
 I_x(y)=
 \frac{\sum_{z\in Z} a_{xz}\phi_R(y-z)}
      {\sum_{z\in Z} \phi_R(y-z)}.
$$
Here $\phi_R$ is the smooth function from §4 of Theorem 2. Integrands
sum to one for $R>J$ by (11), and vanish for $|y-x|>R+J$.
Their integrals are $V+O_N(R^{-N})$ for every $N$, by the same
estimate for the raw volumes of $Z$. Use constant transfers on the
representatives of $X$ to make these integrals exactly $V$. Their
total absolute size at any site decreases faster than any power of $R$.
Moreover the two *model* integrands satisfy
$$
 I_x(y)-\frac{\phi_R(y-x)}{\sum_{x'\in X}\phi_R(y-x')}
             =O(R^{-n-M-1}). \tag{12}
$$
In the numerator of $I_x$ Taylor's formula and (11) give
$(s/m)\phi_R(y-x)+O(R^{-M-1})$. The denominators have ratio
$s/m$ up to an error decreasing faster than any power of $R$ by the
periodic Fourier estimate in §4. This proves (12).

### Integrands in the competitor and near vacancies

Fix $D$ recognizing full $X$-patches, and a deficiency radius
$A>D+4J+10$, before taking $R$ large. Increase $D,J$ if needed to
include an affine basis in nearby $Z$-patches. A site is deficient if
some model position within radius $A$ is missing. At an integration
point $y$ use the following common rule.

* If any deficient site lies within $R+3J+10$ of $y$, use the ordinary
  raw integrands of §4 with denominator from all of $Y$.
* Otherwise, if at least one actual site lies in $B_{R+J+2}(y)$, use
  the formula for $I$ in a chart of such a site, averaging the versions.
  Use actual positions in the bumps, the coefficients from the chart,
  and the sites labeled in $Z$ for that version. Use zero outside
  $B_{R+J+2}(y)$. If the ball is empty all integrands are zero.

In the second rule all needed model positions are present. Indeed
start from the chosen site and take in its chart any model point
within $R+J+3$ of $y$ in the coordinates of the chart. Subdivide the
segment to it in steps of length at most one, rounding interior vertices
to model points within $J$. Steps are now at most $2J+1$, remaining
within $R+2J+3$ of $y$. A first missing step would make its predecessor
deficient by §3 of Theorem 2, impossible for sufficiently small error.
Here and throughout the given chart radius $L$ is taken large enough
at the end. Thus every contributing rigid site has its entire finite
list of receiving sites present. The denominator is positive and close
to its full model value for small errors. The integrands sum to one.
The choice of chart has no effect after averaging by §3. These
integrands are uniformly bounded with fixed range. Despite the possible
signs, summing their integrals over centers in a ball is bounded above
by the ball volume plus $O_R(T^{n-1})$. Indeed interior integration
points receive total at most one and boundary points have bounded
total absolute contribution.

Compare the integrands in a chart of the receiving point. The second
rule differs from its model value by $O_R(\epsilon)$ by smoothness.
The first rule gives the lower estimate of §4, pointwise before
integration, with the full-model ordinary integrand used for comparison.
By (12) the switch costs at most $O(R^{-M-1})$ in the integral and
only affects sites within $2R+4J+12$ of a deficient one. At deficient
sites the ordinary rule operates throughout their integration balls,
giving the gain $cR^{-n}$ from (3). Use the constant transfers only
between sites full to $D$, just as before. They work completely at all
nondeficient sites. Consequently, including any bounded-range additional
transfers of size $O_R(\epsilon)$, the general lower estimate is
$$
 W_p\ge V+\tfrac12 cR^{-n}{\bf1}_{p\ \mathrm{deficient}}-C_R\epsilon
       -C R^{-M-1}{\bf1}_{p\ \mathrm{near\ a\ deficient\ site}} .
$$
Only $O(R^n)$ sites per deficient point incur the last cost, with
constant independent of $R$. Fix $R$ so large that these costs can
be absorbed by half the positive term in the sum.

### First variations and completion

In complete patches far from deficiencies, each unaveraged integral
is a fixed combination of raw volumes on $Z$ alone, hence a smooth
function of the nearby $Z$ positions alone. The linear transfer lemma
of §2 of Theorem 2 applies with site rows indexed by $X$ but acting on
fields on $Z$. In detail, use as target rows the positive incident
contact sums of (5) for $Z$, taking zero at $X\setminus Z$. Their sum
over $P$-representatives on an affine field plus arbitrary $P$-periodic
corrections on $Z$ is $\operatorname{covol}(P)\operatorname{tr}A'$.
Indeed sum the original stress identity by averaging the corrections
over the finite quotient of the original period lattice of $Z$ by
$P$. The sum of the integral derivatives on the same field agrees by
(11) and the volume identity on $Z$. Each row difference kills
infinitesimal isometries on $Z$. The proof in §2 now first transfers
rows among the $m$ representatives of $X$, then writes the sum as
a combination of $Z$-contact rows applied to differences by basis
periods of $P$. This last assertion holds because each difference of
a field on $Z$ annihilated by those contact rows is an infinitesimal
isometry by §1, and commuting differences again force it to be constant.
Thus the required finite-range first-order transfers exist. Average the
entire identity over versions, applying the same full-patch cutoffs to
the transfers as before.

For clarity, the final summation uses the following errors. In a version
where $p$ has a label in $Z$ and is full to $H$ in $X$, take its
fitting error $e_p$ and total squared opening $S_p$ computed in $Z$
alone. Use zero otherwise and average over versions. Choose $H$ large
enough for all finite supports above, including the integration rules,
and take it with extra margin $2J+10$. On good sites (full to a larger
$K$) the first-order estimate becomes
$$
 W_p\ge V+\lambda S_p-C\sum_{|q-p|\le J+2} e_q^2 .
$$
Indeed in each version all positions needed in a Taylor expansion
lie in the $H$-ball of a rigid site within $J+2$ of $p$. Use the
isometry fitting that rigid ball. All integral and transfer functions
in this version depend only on $Z$ there. The square of a single
version's error is bounded by a fixed multiple of the corresponding
averaged error squared. Choosing $K$ sufficiently large ensures that
only the second integration rule operates at such $p$.

Estimate (8) follows within each version from the finite formulas and
contact paths in $Z$. Neighboring charts full in $X$ transport a version
to one of the finite list, as in Theorem 3. For the bound on bad-site
counts use the path with steps $\le2J+1$ in $X$ constructed above.
All interaction ranges are fixed. Thus the enlarged sum of squared
errors costs $O(\epsilon\sum e_p)$ up to boundary terms. The summation
in §6 of Theorem 2 proves the claim.

## An 11D example with a free slide

Use the [shortened Witt core](../../external/alexlegeartis_SpherePackings/research/witt11_phase_slip_20261127/README.md).
Fix a coordinate of the 12-bit Julin code to zero, delete it, and
remove the remaining weight-ten word. The 71 words have connected
coordinate graphs by the [code checker](codes.py), giving the two
reference properties by [the binary proof](codes.md#1-binary-distance-four).
All core words differ from the 11-dimensional all-ones vector $u$
in at least five bits. Adjoin any one full coset
$u+t e_i+2\mathbb Z^{11}$ with $|t|\le1$. Squared separation stays
at least four since the nearest squared distance to the core is at least
$5-2|t|+t^2$. Theorem 4 gives a sharp local center density bound
$9/256$ for each such model with no rigidity required of the added
coset. The condition remains local to one model with fixed $i,t$.

