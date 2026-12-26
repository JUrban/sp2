# Metric labels without parity of triangle sums

The [binary angular proof](../../a46/hybrid/binary/README.md)
works with the following weakened hypothesis. Give each site a class,
and an independent parity within that class. Suppose the classes carry
a symmetric **integer** metric $K$ with values in $[0,7]$, and
$$
 K(A,B)+K(B,C)+K(C,A)\le14
$$
for every triple. Allow odd perimeter. Require squared planar gaps
at least $2-K/4$ between different classes, and one or two for equal
classes according as the parities differ or agree. Select $K\le3$.
Then the same finite inequality holds for the number of sites and
the area of the union of radius-$1/\sqrt2$ disks.

This also gives the strict angular tests used under perturbations in
the [ledger](../binary/ledger.md). Here the lower bounds may have
uniform $o(1)$ errors, with the same additional single-class estimates
as in the ledger. The signed critical-triangle surpluses there still
need their separate treatment for a perturbed packing.

## Audit of label uses

1. A selected compact direction has the central class or distance
   three, by the pair bounds. Selected neighbors have mutual square
   at least $1/2$ by the triangle inequality. Class-zero statements
   and the parity restrictions within each class are unchanged. The
   mixed-corner exclusion uses only the equal class at the base,
   the lower bound $5/4$ to a different selected class and the mutual
   $1/2$ bound. This suffices for all grouped and transferred
   ordinary corners.
2. On a negative triple the three $K$ values are at least four.
   The possibilities up to order are
   $$(4,4,4),\quad(4,4,5),\quad(4,4,6),\quad(4,5,5).$$
   Their sum is at most 14, giving the same centroid lower cutoff
   $5/18$ for squared radius. A weak pair of square $1/2$ has the
   other two reference squares one. All other squares are at least
   $3/4$. Thus the lower radii, monotonicity tests and companion
   cases in [multiplicity](../../a46/hybrid/binary/multiplicity.md)
   remain valid. First-kind companions have their original site's
   class. At an apex two companions add just one new class, at
   distance three from the apex. At most one other original can
   have distance seven to this class, since two such distances
   would force their mutual distance zero by the perimeter bound.
   Omitting such a site leaves the cyclic test on four sites.
3. For the [block accounting](../../a46/hybrid/binary/area.md),
   any two endpoints from the center have mutual $K\le6$ by the
   perimeter bound (both distances to the center are at least
   four). Their mutual square is at least $1/2$, including the
   equal-class case. The gap bound $T-i$ to a compact direction
   at distance three follows from the same perimeter inequality.
   The negative signatures above satisfy $|x-y|\le c$ throughout
   the indicated radial boxes. In the new case the signatures
   are permutations of $(1,1,3/4)$. If $a=1/2$, $b=c=1$ as before,
   so the total-width test on two possible exceptions is unchanged.
   For an exceptional bearing the class and parity restriction is
   also unchanged.

## Independent finite tests

[verify.py](verify.py) constructs every ordered negative signature
and every possible fourth-class pattern by enforcing just the four
triangle inequalities (one set for each triple) and the perimeter
bounds. It uses the [rational arithmetic](../binary/audit.py)
described in the [binary audit](../binary/README.md#independent-arithmetic-audit).
The letter $H$ used in the code for a class pair at distance zero
corresponds to reference square one, while the separate flag for
zero distinguishes it from distance four. The fourth class can
coincide with an existing class. No metric extension to a Hamming
cube is invoked.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 15 venv/bin/python -B sprint/a53/rotation/verify.py
```

All ten ordered negative signatures and 912 fourth-class patterns
pass. See [the log](verify.log). The smallest terminal lower bound
in the block charge test exceeds $0.0000472$ in its test units.
The strict estimates on the closed covers imply the same robustness
by continuity as in the ledger.
