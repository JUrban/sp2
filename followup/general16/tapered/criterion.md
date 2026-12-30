# Putting the three weighted kissing bounds into the density proof

[Underlying inequality](../../solo16/universal/criterion.md) · [Variable shares](../flat/criterion.md) · [Weighted kissing theorem](../mean280/taper/total/README.md) · [Earlier transfer](../tier/criterion.md)

Use minimum distance two and put $r=|x-y|^2/4$, $T=1.61$ and
$e=.025$. The long-edge estimates are the [trace estimates on both
sides of a right angle](../flat/criterion.md), with parameter $.016$.
Use the base matrix and the correction by projection through a third
neighbor from the underlying inequality. All the changes here concern
the constant and the diagonal. No four-point overlap table is required.

At any site $x$ of any packing in dimension sixteen the three functions
$$
 b_i(r)=\left(1-\frac{r-1}{\ell_i}\right)_+,\qquad
 (\ell_1,\ell_2,\ell_3)=(1/32,3/80,1/20)
$$
satisfy
$$
 \sum_{y\ne x} b_i(|x-y|^2/4)<M_i,\qquad
 (M_1,M_2,M_3)=(7040,7045,7070).
$$
The angular theorem uses squared lengths $4+s$ so its widths are
$4\ell_i$. This conversion is needed in both checks. All three
supports lie within the short range $[1,T)$.

Let $\nu_i\ge0$. At each site add
$\sum_i \nu_i(M_i-\sum_{y\ne x} b_i(r))$ to the nonnegative
local expression. This changes $g/2$ to $g/2+\nu\cdot M$ and
$D$ to $D-\nu\cdot b$. The triangle and long-edge conditions are
unaltered. Both the added inequality and the underlying angular
inequalities hold on every finite set. With $\sigma=16$ the upper
bound for ball density becomes
$$
 \frac{256}{8!Q(0)}
 \left(P(0)+\frac{g/2+\nu\cdot M}{65535}\right).
$$

The prices are integers in `taper_counts` divided by the unit of
the original Gram matrices. The [first check](../../solo16/universal/ucore.py)
works in the normalized variable $(r-1)/(T-1)$ and determines each
linear piece by its right endpoint. The [second check](../../solo16/universal/crosscheck.py)
splits at $33/32,83/80,21/20$ in $r$ and uses the left endpoint.
Both polynomial formulas agree at a breakpoint. The
[regression test](regression.py) uses a previous input with and
without positive fees, recomputes the quotient and verifies that the
data passed to the domain tests are unchanged.

## Comparison and finite sets

As in the [radial comparison](../radial/README.md), replace the
radial pair by $P_*,Q_*$. Require $P_*(16r)\le P(16r)$ throughout
$1\le r\le4+2e$, $P_*(16r)\le0$ thereafter and
$Q_*(t)\ge0$ on $t\ge0$, with $Q_*(0)>0$. The first comparison
preserves the diagonal inequality including all three pieces and
preserves every long-edge test. Beyond that interval the shares
vanish. This proves the same quotient with $P_*,Q_*$.

For the finite statement take an additional comparison pair satisfying
the [spectral multiplier condition](../volume/README.md). If its
quotient is $b$, the volume of the union of balls of radius $\sqrt3$
on any finite packing is at least $\pi^8/(8!b)$ per point. Apply to
every subset for the disjoint allocation in the volume theorem.
Both comparisons are checked by [rational subdivision](check.py) and
[separate root isolation](cross.py). The shared local certificate
is identified by its SHA-256 digest.
## Keep the unused allowances

Use one of the two comparison pairs. Put $N=65535$,
$F(x)=N e^{-2|x|^2}P_*(4|x|^2)$ and
$$
 A=F(0)+g/2+\nu\cdot M,\qquad
 s(p,X)=\nu\cdot(M-W(p,X))/A,
 \qquad W_i(p,X)=\sum_{q\in X\setminus\{p\}}b_i(r_{pq}).
$$
The [integer data](surplus.log) give $5\nu\cdot M<A$.
On a finite set $X$ the actual nonnegative local expression at $p$
after adding the three prices is at least $A s(p,X)$.
Thus the energy of the unit point masses with kernel $F$ is at
most $A\#X(1-\bar s)$, with $\bar s$ the mean over $p\in X$.
With the first comparison this reduces the density bound along a
sequence by the factor $1-\lim\bar s$ if that limit exists.

With the finite comparison, let $m$ be the volume bound from the
multiplier. The Cauchy–Schwarz argument gives a union volume of at
least $m\#X/(1-\bar s)$. Fix $0\le a\le 1/5$ and let $\mathcal P$
be a whole packing. It admits the allocation
$$
 v_p=m(1-2a+s(p,\mathcal P))/(1-a)^2 .
$$
Indeed $s(p,\mathcal P)\le s(p,X)$ on every finite subset $X$.
Summing the demands over that subset and applying the tangent at
$a$ to $1/(1-\bar s)$ shows its union has sufficient volume. The
usual finite flow and compactness argument now applies. Taking
$a=0$ gives every center more than $10.5396277948267$. In the same
allocation any center without a neighbor below squared distance
$4.2$ receives more than $12.37266$.
