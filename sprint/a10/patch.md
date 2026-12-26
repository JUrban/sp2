# A radius-32 criterion for Kummer with incomplete neighborhoods

Use the original coordinates with minimum distance $\sqrt{32}$.
Let $X$ be the [Kummer model](../../constructions/kummer26/README.md).

**Theorem 5.** There is an $\epsilon>0$ with the following property.
Let $Y\subset\mathbb R^{26}$ have minimum distance at least $\sqrt{32}$.
At each $p\in Y$ ask for an injective labeling $q\mapsto a(q)\in X$
of the sites in the ball of radius **32** about $p$, and an orthogonal
map $Q$ such that
$$
 |q-p-Q(a(q)-a(p))|\le\epsilon .
$$
Require that **at most 1023** sites of $X$ within radius **8.5** of
$a(p)$ are missing from the labels. Impose no lower occupancy outside
that inner radius. Both the labels and the frame may be chosen
independently at each site.

Then the upper center density is at most $2/h$, with equality for
periodic $Y$ only at an isometric copy of $X$. The uniform counting
remainder in [Theorem 2](local.md) also holds. This makes the patch
radius explicit for a class of incomplete neighborhoods. The positional
tolerance is still existential. Theorem 2 itself has no vacancy-count
restriction but uses an unspecified larger radius.

## 1. Finite facts

Use $P,H,M=4D_{24},U,V$ as in the
[supercell proof](README.md), writing $x_i$ for the eight motif sites.
The following facts are verified in `python sprint/a10/patch.py`
with NumPy and SymPy. See the [replay](patch.log).

1. If $x_j+x_k-2x_i\in P$, then $i=j=k$.
2. Each radius-8.5 model ball centered at a site contains at least
   6064 sites of **each other** motif type modulo $P$.
3. At least 1050 periods in $U+V+H$ have length less than 8.5.
4. The horizontal binary code has 215 weight-eight and 592 weight-twelve
   words. Any two axes belong to at least 120 weight-twelve supports,
   and any four axes belong to at least 16.

For the first test use the [verified coordinate grid](../../constructions/kummer26/verify_algebraic.py)
of step $1/g=10^{-8}$. In a putative progression the last coordinate
bounds the $V$ coefficient by one in absolute value, since the motif
span is below five and $2h>6.9$. The penultimate span below three then
bounds the difference between the $U,V$ coefficients by one.
The grid error in norm is at most $5\sqrt{26}/g<26/g$ since $U$
is exact. Exhausting these coefficients and minimizing over horizontal
residues rules out each nonconstant progression. For the second test
we merely count one nearest horizontal point per admissible residue
for each pair of oblique coefficients in $\{-1,0,1\}^2$. The third
test enumerates all needed nearby horizontal vectors for one pair
of coefficients. Both use a radius reduced by $26/g$, covering
the rounding errors. In these tests the components of the nearest
horizontal residuals have magnitude at most $2g$. Even the sum of
24 squares and a $16g^2$ parity correction fits signed 64-bit arithmetic.

## 2. Recognition despite deletions

Any isometry mapping a radius-8.5 model ball with up to 1023 deletions
into $X$, retaining the center, extends as the same isometry to a
symmetry of $X$. Indeed write $F$ for its orthogonal part. For any
period $s$ whose opposite steps from the center are both present,
fact 1 gives $Fs\in P$. We show these surviving periods generate $P$.

For a weight-twelve code support all sign choices of entries $\pm2$
on the support with an even number of minus signs lie in $H$. Their
length is $\sqrt{48}$. Consider any two axes and prescribe a relative
sign. On each support through these axes choose the signs there, fixing
the first one positive and the relative sign as prescribed. There are
$2^9$ choices on the other ten axes. Group them into 256 pairs by
simultaneously reversing those ten signs. Each pair represents two
antipodal lines of periods. The sum of the two periods is four times
the indicated signed root on the chosen axes. The 256 groups are
disjoint including their antipodes, separately on each of at least
120 supports. At most 1023 deletions cannot spoil all groups.
Thus the survivors generate $M$.

On each of the 1024 odd residues of $H/M$ the unit representative
$q$ gives 24 opposite-step candidates $q-4q_i e_i$, of squared norm
32. Losing the entire residue in the sense of losing at least one
orientation for each candidate requires 24 deletions, and the same
deletions can affect only its negative residue. Thus at least
$1024-2\lfloor1023/24\rfloor>512$ odd classes survive. Their
differences cover the entire even subgroup of order 1024 because
any two subsets of more than half this size in the odd coset intersect.
Together with an odd class they generate $H/M$.

There are also 1024 periods $(q,4,0)$ in $U+H$, one per sign word $q$,
since the sum of its entries is divisible by eight. They give 1024
distinct antipodal pairs. Some opposite pair survives. Finally fact 3
gives a surviving pair from $U+V+H$ and its negative. This proves the
generation claim. Consequently $FP\subseteq P$ and equality follows by
covolume. Fact 2 and the retained center supply at least one site in
each motif type. Their images represent eight distinct classes modulo
$P$, proving recognition.

## 3. Propagation and the distance to a component

First take an exact packing with the stated neighborhoods at zero error,
using open outer balls if desired. Join its points at distances at most
23. At the two ends of an edge, the smaller radius-8.5 patch at one end
lies in the other's radius-32 chart because $23+8.5<32$. By §2 the
two charts differ by a symmetry of $X$. Hence each component can be
placed by a single isometry inside $X$, with the same bound of 1023
omissions in every inner ball. In particular every represented inner
neighbor belongs to that component.

Such a component has covering radius less than 23 in the whole space.
To see this take a nearest occupied site $p$ of the component to an
arbitrary point. In the model frame write the vector from $p$ to the
point as $(a,b,c)$ with $a\in\mathbb R^{24}$. For every surviving
opposite pair of period steps $s$ from $p$,
$$
 |(a,b,c)\cdot s|\le |s|^2/2. \tag{13}
$$

* Choose any four horizontal axes and signs agreeing with those of $a$
  there. On a weight-twelve support containing them take $2$ times the
  signs there and all parity-allowed choices on the remaining eight.
  There are $2^7$ choices. Pair by reversing the remaining eight, giving
  64 groups of two antipodal lines. By fact 4 at least $16\cdot64=1024$
  such disjoint groups exist. One survives entirely. Adding the two
  inequalities in (13) gives the bound **12** on the sum of the four
  absolute components. If $t$ is the fourth largest magnitude, then
  $0\le t\le3$ and
  $$
    |a|^2\le(12-3t)^2+23t^2\le216.
  $$
  For the first bound concentrate the excess over $t$ of the four largest
  entries on just one of them. The second follows by convexity.
* The periods $(u,4,0)$ on a weight-eight support, with $u$ equal to
  $\pm2$ on the support and an odd number of minus signs, belong to
  $U+H$. Pair $u$ with $-u$. Each of the 215 supports gives 64 disjoint
  groups including the antipodes. At least one group survives, so
  $|b|\le6$ by the same addition, with squared length 48.
* A surviving opposite pair from fact 3 has penultimate component zero,
  final component $2h>6.9$ up to sign, and horizontal norm less than
  five. Thus
  $$
    |c|\le(8.5^2/2+5\sqrt{216})/6.9<16.
  $$

Therefore the squared distance is at most $216+36+256=508<23^2$.
There can be no other component, since every point of another one
would be joined to this component. Every nonempty exact configuration
is consequently a subset of a single isometric copy of $X$.

## 4. Positive tolerance

Fix the radius $L$ and positive tolerance from Theorem 2. All sufficiently
small tolerances in the current statement imply its local condition.
Otherwise take a sequence of counterexamples to that implication,
translating a violating site in each to zero, with errors tending to
zero. By separation take a subsequence converging locally to a
separated point set containing zero. Such a subsequence follows by
successive compactness on bounded balls and a diagonal selection.
At every limiting site pass to the limit in the radius-32 charts.
After reducing the center label modulo $P$ there are finitely many
label choices in bounded regions and the orthogonal group is compact.
Every actual point at distance strictly below 32 is included in the
limit chart. The inner occupancy requirement passes to the limit,
since its finitely many labeled points remain well inside radius 32.
Thus §3 places the limit inside the model. On the fixed radius-$L$
ball, match each approximating point to its nearby limiting point
in a slightly larger ball. This assignment is injective by separation,
with errors tending to zero, contradicting the chosen violation at zero.
Theorem 2 now proves the claim.

