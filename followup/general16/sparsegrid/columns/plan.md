# Can contact inequalities remove the periods?

On the integer lifts $H$ of the extended Hamming code on $V=\mathbb F_2^4$ use separation squared eight. The target fraction is $1/128$. Divide coordinates by $\sqrt2$ to recover unit balls. See the [earlier result with periods](../paired/README.md), the [reciprocal grid problem](../README.md) and the [reason to pursue this](../../defect/transport/README.md). The following two inequalities need **no periods** and give a new way to supply the deficit in scalar Fourier bounds.

## Separate contributions to the contact number

At one occupied site count contacts of the following four forms, with arbitrary signs.

* $A$ has two doubled positions.
* $B$ has one doubled position and an affine plane of four single entries off it.
* $C$ has eight single entries whose support is not an affine hyperplane.
* $D$ has eight single entries on an affine hyperplane.

Every contact has one of these forms since the odd positions have even cardinality, sum to zero in $V$, and cannot have size two. We claim
\[
  A+B/2\le480,\qquad C+D+B/2\le3840 .
\]

For each of 32 signed positions $i$ project the neighbors with entry $+2$ at that signed position by forgetting this coordinate. The remaining vectors have squared length four, pairwise nonpositive products and dimension fifteen. At most thirty are possible. Indeed their unit normalizations with products $t$ have $\sum (t^2+t)\ge m^2/15$ for $m$ vectors, including the diagonal, by the matrix trace bound and the squared length of the sum. The left side is at most $2m$. Equality requires fifteen orthogonal antipodal pairs. Summing over the positions gives the first inequality.

For the other one take the $3840$ positions of type $D$ with even sign parity. A present contact of type $B,C$ or odd $D$ forbids respectively $4,8,8$ of these positions by having inner product six. For $B$ use the hyperplane spanned by the five positions with matching signs on those five and even total parity. For odd $D$ change one sign. For $C$ the support meets every affine hyperplane evenly, by the Hamming conditions. The sums of all 15 nontrivial binary characters over the support have squares totaling $16\cdot8-8^2=64$ and take values $0,\pm4$. Thus four hyperplanes meet it in six places. Each gives two sign choices. For a missing position $p$ of even $D$, the displacements from $p$ to the contacts counted there have squared length four, inner product $-2$ with $p$ and mutual products at most zero. For $k$ displacements their squared sum is between $k^2/2$ and $4k$. Hence $k\le8$, proving the second inequality. This is the projection step of the [contact proof](../kiss/README.md).

## Proposed test

Let $a,d\ge0$. Use a scalar Fourier weight with values $X-480a-3840d$ at zero and $a,(a+d)/2,d,d$ on the four types, unrestricted at squared norms four and six, nonpositive elsewhere. If its sum is $128X>0$ and its transform is nonnegative, the desired bound follows by the two inequalities and the usual sum of squares. A finite-period test must check all frequencies trivial on its periods. With no periods one must cover the whole torus or replace the test.

* A promising choice for the old four-step periods has $X=6144$, $a=0$, $d=1$, values 84 at squared norm four and 12 at six, and $-1/80$ on the signed seven doubled entries supported inside a hyperplane. This test takes **negative** values at some continuous frequencies. Check which larger period cells are possible.
* With no periods, try to make the price of an extra positive term at squared norm ten small. The simplest such term has a doubled entry and six singles. Each such pair can be charged at a signed position in the first inequality, by adding an outer shell of squared radius six to the fifteen-dimensional count.
* A saturated position has both signs on every occupied line. Propagating between adjacent slices forces whole arithmetic progressions in the fully saturated case. Can an approximate version control the Fourier modes where the small table fails?

The single-site contact inequalities are proved above. The Fourier tests and the propagation proposal are research questions at this stage.
