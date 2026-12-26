# A local density theorem with independent frames and vacancies

**Theorem 2.** Suppose a periodic reference packing $X\subset\mathbb R^n$
of minimum distance $r$ satisfies [properties 1 and 2](README.md#two-properties-of-the-reference-framework).
Write $V=\operatorname{covol}(P)/m$ for its volume per point.
There are finite $L$ and positive $\epsilon$ with the following property.
Let $Y$ have minimum distance at least $r$. For each $p\in Y$ assume that
the points of $Y\cap B_L(p)$ can be labeled injectively by points of
$X$, with labels $a(q)$ satisfying
$$
 |q-p-Q_p(a(q)-a(p))|\le\epsilon
 \qquad(q\in Y\cap B_L(p)) \tag{2}
$$
for some orthogonal $Q_p$. The labels and frame may be chosen independently
at each site. There is **no requirement that nearby model positions
be occupied**. Then
$$
 \#(Y\cap B_T(y))\, V \le |B_T| + O(T^{n-1}) \qquad (T\ge1)
$$
uniformly in $y$ and $Y$. Equality in upper number density for a periodic
$Y$ forces it to be isometric to $X$. The constants, including the
tolerance, depend only on $X$ and are existential.

In particular the upper center density for the 26-dimensional Kummer
model under (2) is exactly $2/h$, attained by the original packing.
This includes aperiodic perturbations. Removing one point shows why
density equality cannot force global congruence for arbitrary $Y$.

The proof has two steps of linear algebra and then a volume estimate.
The first step turns rigidity at all complex characters into control of
each fixed patch from contacts on some larger finite patch. In the
second step we redistribute a local volume measurement so that its
first variation at each model site is a positive sum of extensions of
incident contacts. The redistribution has bounded range and cancels in
large-ball counts. We also arrange a fixed gain near vacancies.

## 1. Infinite motions and finite formulas

Use the notation of [Theorem 1](README.md). For any field
$u:X\to\mathbb R^n$ define the contact row
$$
 D_{ab}(u)=2(b-a)\cdot(u(b)-u(a))\qquad (|b-a|=r).
$$
The only fields annihilated by all these rows are infinitesimal
isometries $u(a)=Ba+c$, $B^T=-B$. No boundedness is assumed.

To prove this claim, use coordinates in a basis of $P$. Form the Laurent
polynomial matrix with $mn$ columns and rows
$2s_e\cdot(Z^t u_j-u_i)$, with $Z^t$ the monomial of the integer
coordinates of $t$. By property 2 its maximal minors have common zero
set just $(1,\ldots,1)$ on $(\mathbb C^\times)^n$. At identity the
translations are in its kernel. The Hilbert Nullstellensatz gives for
each $k$ a power of $Z_k-1$ in the ideal of maximal minors. Equivalently
apply the usual polynomial form with extra variables $W_k$ and equations
$Z_k W_k-1=0$. Substitute commuting shifts of fields by the period
basis vectors for $Z_k$. Each maximal minor annihilates each component
of a solution by the square adjugate identity. Hence every field in the
kernel is a polynomial on each translate of $P$. Indeed a sequence on
$\mathbb Z$ killed by the $d$th difference is a polynomial of degree
below $d$ by interpolation and the two-sided recurrence. Apply this one
coordinate at a time.

An affine solution on each translate has the form $u(z+x_i)=B_i z+c_i$.
Equating the coefficients of $z$ and applying property 1 with $A=0$
shows the $B_i$ all agree. Property 1 applied again with $A=B_i$ and
$v_i=c_i-Ax_i$ gives the claim in this case. A polynomial solution of
higher degree would give one of degree exactly two by taking differences.
Each first difference $\Delta_t u=u(\,\cdot+t)-u$ of that solution is
then $B_t a+c_t$ at $a$, with $B_t$ skew. Commutation gives
$B_t s=B_s t$ for basis vectors $s,t$. Thus
$\langle B_t s,v\rangle$ on basis triples is symmetric in the first
two slots and antisymmetric in the last two. Cycling the transpositions
gives its own negative, so it vanishes. This contradicts degree two.

Two consequences will be useful.

* Any finitely supported linear functional on fields that kills infinitesimal
  isometries is a **finite** linear combination of contact rows. Indeed
  outside their algebraic span a separating linear functional on the space
  of finitely supported rows exists by basis extension. Such a functional
  is simply an unrestricted field.
* The contact graph is connected. Otherwise translating one component
  alone is a bounded nonconstant infinitesimal motion.

## 2. Moving first derivatives between sites

Let $f_a$ be a $P$-periodic collection of finitely supported linear
functionals on fields, each killing infinitesimal isometries. Assume
$\sum_i f_{x_i}(u)=0$ whenever $u(z+x_i)=A(z+x_i)+v_i$.
There are $P$-periodic antisymmetric transfers $b_{ab}=-b_{ba}$, of
finite range and finite support, each a finite linear combination of
contact rows, such that
$$
 f_a=\sum_b b_{ab}.
$$

Indeed send the rows at the other representatives to the first one by
taking $b_{x_i x_1}=f_{x_i}$ for $i>1$, and their translates and reverses.
This leaves the row $f=\sum_i f_{x_i}$ to obtain at $x_1$.
It is a finite sum of rows $c\circ\Delta_t$ for contact combinations
$c$ and basis periods $t$. To see this, the common kernel of all
$D_{ab}\circ\Delta_t$ consists precisely of affine fields with arbitrary
motif shifts. Each $\Delta_t u$ is an infinitesimal isometry by §1,
so the same skew-symmetry argument forces it to be constant. The
assertion follows by the same algebraic separation argument.
For each summand put the transfer $-c$ from $x_1$ to $x_1-t$ and
extend by translation and antisymmetry, adding contributions. At
$x_1$ this gives $-c(u)+c(u(\,\cdot+t))$ as desired.

The analogous assertion for constant site values summing to zero
needs only the transfers within one cell. In both assertions one can
average the entire identity over the symmetry group of $X$ modulo $P$
when an intrinsic identity is desired. There are finitely many cosets.
Indeed images of one point modulo $P$ and of finitely many independent
displacement vectors have finitely many possibilities by local finiteness.
Average the pushforwards over $gP$. Periodicity makes the choices of
representative immaterial.

## 3. Recognizing full patches

Call a ball about a model point *full* in a chart (2) if every model
site in the ball occurs as a label. All fixed radii at which fullness is
tested will avoid model distances, and comparisons will be made far
enough inside the given chart. A positive margin around each such radius
exists since the model distances are locally finite.

There is a finite radius $D$ such that an exact isometric inclusion of
the **full** model $D$-ball about any site into $X$ extends to a global
symmetry. First, an isometry mapping all of $X$ into $X$ is onto.
If $gX\subseteq X$, all the vectors of the rotated period lattice of
$gX$ belong to $X-X$, a finite union of cosets of $P$. This lattice
therefore has a finite-index intersection with $P$. Counting in a
common period gives equality. Now choose a radius containing an affine
basis about each site. There are only finitely many possible isometries
of these patches into $X$ modulo target translations by $P$, using the
$m$ source types. Increase the radius to exclude each candidate failing
on some model point. We may increase $D$ further at will.

Consequently any chart full to radius $D$ at a site agrees, up to a
symmetry of $X$, with any other chart around that site on any prescribed
bounded common region for sufficiently small $\epsilon$. Both charts
must cover that region and the full $D$-ball with margin. The assertion
applies also to charts recentered at another actual site, whose errors
are at most $2\epsilon$. For a proof by contradiction let errors tend
to zero, reduce the labels of the center modulo $P$ and take a subsequence
of the two frames. On a bounded region there are only finitely many
label correspondences. The limiting correspondence on the full $D$-ball
is an isometry into $X$, hence a symmetry. It gives the same labels
throughout the region since an affine basis determines the isometry.
Thus the label agreement is exact even though the frames may differ
slightly. We use this principle only for finitely many fixed radii
before choosing $L$ large and $\epsilon$ small.

## 4. A volume allocation with a vacancy gain

Choose a smooth radial function $\phi$ on $\mathbb R^n$ positive
inside the unit ball and zero outside. Set $\phi_R(y)=\phi(y/R)$.
Use at each site $p$ of any packing $Y$ the raw volume
$$
 U_p(Y)=\int_{|y-p|<R}
 \frac{\phi_R(y-p)}{\sum_{q\in Y}\phi_R(y-q)}\,dy.
$$
Only sites within $2R$ matter. The integrands extended by zero sum to at
most one pointwise.

For the periodic model, as $R$ grows, uniformly in $y$,
$$
 M(y)=\sum_{a\in X}\phi_R(y-a)
      = R^n\int\phi\,/V+O_N(R^{-N})
$$
for every $N$. Indeed the periodic Fourier series has constant coefficient
as displayed. The coefficient at a nonzero dual vector $\xi$ is bounded
by $C_jR^n(R|\xi|)^{-j}$ by integration by parts. Take $j>n+N$.
Thus $U_a(X)=V+O_N(R^{-N})$ for all $N$, and the $m$ raw volumes sum
exactly to $\operatorname{covol}(P)$ once $R$ exceeds the covering
radius. Use the constant transfers of §2 to give $V-U_a(X)$ at site $a$,
averaging over symmetries. Call them $b^0_{ab}$. Their range is at most
the diameter $J$ of the motif, independently of $R$, and their total
absolute size at any site is $o(R^{-n})$.

Fix $A>D+J+2$, also larger than $r+2$. Call a site *deficient* if
its chart is missing a model position within radius $A$. For $R>4A$
a chart covering the $2R+2$ neighborhood gives
$$
 U_p(Y)\ge U_{a(p)}(X)+c R^{-n}{\bf1}_{p\ \mathrm{deficient}}
                         - C_R\epsilon, \tag{3}
$$
where $c>0$ is independent of sufficiently large $R$. To verify this,
use coordinates of the chart centered at $p$ with the frame undone.
Throughout the integration ball the denominator is at most the model
denominator plus $O_R(\epsilon)$ by smoothness, deleting the term of
one missing site in the deficient case. Model positions outside the
chart's reach contribute zero. Use $1/u\ge 1/v+(v-u)/v^2$ for the
actual and model denominators $u,v>0$. On the ball of radius $R/4$
both the numerator and the missing term are bounded below independently
of $R$, and $v=O(R^n)$, proving (3).

Fix $R$ sufficiently large that the model volume errors and the sum of
absolute constant transfer sizes at a site together are below $cR^{-n}/2$.
Use $b^0$ on actual pairs only if both endpoints are full to $D$.
The value is read from the chart of either endpoint within range $J+1$,
and is zero for farther pairs. This rule is antisymmetric by §3.
At every nondeficient point all prescribed transfers are present since
all model neighbors in range are themselves full to $D$.
Consequently
$$
 U_p(Y)+\sum_q b^0_{pq}\ \ge\
 V+\beta{\bf1}_{p\ \mathrm{deficient}}-C_R\epsilon,\qquad
 \beta=c R^{-n}/2>0. \tag{4}
$$
Here and below the same letters denote transfers read on the actual
packing.

## 5. The first variation

The raw volume at a full model patch is a smooth function of the
neighboring positions, invariant under isometries. Use the integration
variable relative to the center. The model denominator is bounded
away from zero on the closed ball, and remains so for small movements
of all the finitely many relevant points. The gradient $dU_a$ kills
infinitesimal isometries. Summing over representatives gives on fields
$u(z+x_i)=A'(z+x_i)+v_i$
$$
 \sum_i dU_{x_i}(u)=\operatorname{covol}(P)\operatorname{tr}A',
$$
by differentiating the sum of raw volumes, which still equals the new
period volume. Small changes of periods and motif preserve coverage by
the $R$-balls by the strict margin in the choice of $R$.

Apply §2 to the site rows
$$
 f_a=\frac{\operatorname{covol}(P)}2
          \sum_{b:\ |b-a|=r}w_{ab} D_{ab}-dU_a.
$$
Here $w_{ab}$ is the stress of the corresponding unoriented edge orbit.
The hypothesis on their sum follows from property 1, each orbit being
counted at both ends. Average the resulting identity over the symmetry
group as before. This gives invariant positive weights $\lambda_{ab}$
and antisymmetric transfers $b^1_{ab}$, each a finite linear combination
of contact rows, such that
$$
 dU_a+\sum_b b^1_{ab}=\sum_{b:\ |b-a|=r}\lambda_{ab}D_{ab}. \tag{5}
$$
Average the actual coefficient lists, retaining antisymmetry and
invariance.

Fix $H$ large enough to contain with margin all points needed at an
endpoint for these transfers, including their other endpoints and the
contact pairs in the lists. Take $H>2R+3$ and larger than $D+r+3$.
At a site $p$ full to $H$ let $e_p$ be the least maximum error of a
centered isometry fitting its labeled $H$-ball. Let $S_p$ be the sum of
squared openings
$$
 |q-p|^2-r^2
$$
of all incident model contacts in this chart. These are nonnegative by
separation. Both quantities are independent of the chart by §3.
Elsewhere set both to zero. We have $0\le e_p\le\epsilon$,
$0\le S_p\le C\epsilon$.

On actual pairs apply $b^1$ only if both endpoints are full to $H$,
using the chart at either end and the finite model range enlarged by
one for the distance cutoff. Evaluate each contact row in the list as
the squared opening of the corresponding actual pair. These numbers
are $O(\epsilon)$, and the transfers are antisymmetric by §3. Define
$$
 W_p=U_p(Y)+\sum_q(b^0_{pq}+b^1_{pq}).
$$
At all sites (4) gives
$$
 W_p\ge V+\beta{\bf1}_{p\ \mathrm{deficient}}-C\epsilon. \tag{6}
$$
If the chart is full to $2H+3$ all transfers at $p$ operate. In the
best fitting frame on its $H$-ball, Taylor expansion in (5) now gives
$$
 W_p\ge V+\lambda S_p-C e_p^2 \tag{7}
$$
for a fixed $\lambda>0$. Indeed each squared opening has linear part
$D_{ab}$ in the fitting errors and an error at most $4e_p^2$.
The constants in all estimates are uniform by periodicity and finite
support.

## 6. Interior estimates and summation

There exist fixed finite radii $K>2H+3$ and $B$ such that at a site
*p* full to $K$, called *good*, we have
$$
 e_p\le C\sum_{q\in Y\cap B_B(p)} (S_q+e_q^2). \tag{8}
$$

Here is a detailed verification. Each squared distance derivative for
a pair in the model $H$-ball kills infinitesimal isometries. By §1 it
is a finite sum of contact derivatives with real coefficients. For all
pairs and all center types this uses a fixed finite set of points per
center type. Connect these points and the $H$-ball to the center by
finite paths of contacts. Choose $K$ so large that all path vertices
together with their $H$-balls have room to spare in the model $K$-ball.
Take $B>K+2$. At a good site all these vertices are present and full
to $H$ with compatible labels by §3.

After matching the center in its best frame, every point in the finite
formulas has positional error $O(\sum e_q)$ summed over these path
vertices. To see this, compare successive best isometries in the
coordinates of the single chart at $p$. Their two $H$-balls contain a
common affine basis since the step is a contact and $H>D+r+3$. The
isometries differ on that basis by at most the sum of the two fitting
errors. By affine interpolation they differ by at most a fixed multiple
of this sum on the whole finite set. Sum along each path. The squared
error is therefore $O(\sum e_q^2)$ by bounded path sizes. Applying the
finite formulas, replacing each linearized squared distance by its actual
change at this cost, bounds all squared distance changes inside the
$H$-ball by the right side of (8).

Finally $e_p$ is bounded by a constant times the maximum absolute squared
distance change there. Indeed the pair data give the Gram matrix of
vectors based at $p$. For a basis among them, the linear map to the
matched basis has Gram error of that order, so its polar orthogonal
factor fits the basis to that accuracy. The inner products with the
basis then give the same order of error for all other points. This proves
(8).

Every site failing fullness to $K$ is called bad. It is at bounded
distance from a deficient site. In the model chart take a path of contacts
to a missing point of the $K$-ball, choosing from fixed paths for each
type and target. The last occupied site before the first missing step
is deficient. Indeed if it were full to $A$ in its own chart, comparison
with the recentered initial chart by §3 would supply the missing
neighbor. Here paths may leave the $K$-ball. Fix $L$ much larger than
all path radii and comparison regions used above, then fix $\epsilon$
small enough for all comparisons and estimates. In particular every
required recentering sees the whole region being compared.

For sums over any ball of radius $T\ge1$ abbreviate
$E=\sum e_p$, $S=\sum_{\rm good} S_p$, and write $N,N_b,N_d$ for the
numbers of sites, bad sites and deficient sites. All interactions have
fixed bounded range and multiplicity, by separation. Enlarging the
summation region by a fixed thickness costs $O(T^{n-1})$ in each of
these sums. Thus $N_b\le C N_d+O(T^{n-1})$. From (8) and the trivial
bounds on bad sites we get
$$
 E\le C(S+\epsilon N_b+\epsilon E)+O(T^{n-1})
   \le C'(S+\epsilon N_b)+O(T^{n-1}),
$$
where the last estimate absorbs the term in $E$ by further decreasing
$\epsilon$. Since deficient sites are bad, (6) and (7) imply
$$
 \sum W_p\ \ge\ NV+\lambda S+\beta N_d-C\epsilon(E+N_b)
 \ \ge\ NV+c_1(S+N_b+E)-O(T^{n-1})
$$
for some fixed $c_1>0$. The finitely many smallness requirements on
$\epsilon$ depend only on the model. The sum of transfers cancels up to
the boundary term, and the raw volumes sum to at most $|B_{T+R}|$.
This proves the claimed counting bound with an additional stability
term.

For periodic $Y$ choose the charts periodically. Equality of density
forces no bad sites and every $e_p=0$. Starting at any point, its
isometry on the $H$-ball extends unchanged across contacts since full
overlaps agree up to a symmetry and contain an affine basis. Connectivity
of the model contact graph fills the entire model. No other point can
occur, since $H$ exceeds the covering radius and all the actual
neighborhoods in these balls have already been accounted for.
This proves Theorem 2.

