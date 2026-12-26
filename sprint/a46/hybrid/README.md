# The hybrid rank test fails at a single site

The [modified assignment](binary/README.md) proves the sharp density bound for arbitrary half-grid shifts. The [local tolerance theorem](local.md) extends that result to sufficiently small errors on individual projected edges.

Use [the gap-dependent selection](../extended.md). For a point $z$ in the radius-$1/\sqrt2$ disk centered at a projected site $P$, keep $P$ when no selected neighbor is strictly closer to $z$ and all sites strictly closer than $P$ are pairwise selected. The multiplicity is at most two off ties. The retained area can be strictly less than one even in a common frame.

Use these seven sites. Here $h$ denotes the all-halves vector.

| Projected site | Shift modulo $D_7$ |
|---|---|
| $P=(0,0)$ | $0$ |
| $(\pm1,0),(0,\pm1)$ | $e_1$ |
| $U=(99/100,99/100)$ | $(1/2,1/2,1/2,1/2,1/7,0,0)$ |
| $V=(1/2,-3/40)$ | $h$ |

The four axial sites already force $P$'s ordinary selected region to be the unit square $[-1/2,1/2]^2$. Each gap from $V$ to the first five sites has square at least $1/4$, while the internal square is $7/4$. The corresponding minima for $U$ are $4901/5000$ and $50/49$. In each internal calculation a rounding tie corrects parity. In the remaining comparison $UV$, the projected and internal squares are $54973/40000$ and $123/196$, with sum above two.

All three pairs of $P,U,V$ are unselected.

| Pair | Rounding sum | Cutoff |
|---|---|---|
| $PU$ | $15/7$ | $6199/4000$ |
| $PV$ | $7/2$ | $142/125$ |
| $UV$ | $19/14$ | $172919/128000$ |

Within the square $U$ beats $P$ exactly when $x+y>99/100$. This open corner lies wholly on the side where $V$ beats $P$, by checking its vertices. Thus the hybrid area equals
$$
 1-\frac12(1/100)^2=\frac{19999}{20000}.
$$
This disproves the proposed pointwise lower bound. It leaves summed area estimates open. The example can repeat periodically with large period.

Run `venv/bin/python sprint/a46/hybrid/check.py` from the repository root for an exact rational check of all 21 gaps, selections and the corner calculation.

## Extending the selection while retaining the two-edge angular test

Here is a further obstruction for **any** extension retaining the existing selected edges. Keep the five integer positions above and instead use
$$
 U=(999/1000,999/1000),\quad
 V=(1/2,-1/40),\quad T=(3/2,-1/40)
$$
with shifts $(1/2,1/2,1/2,1/2,1/20,0,0)$, $h$, $h+e_1$ respectively. The exact [check](wedge.py) verifies the packing and that the only initially selected edges are the four axial edges and $VT$.

Any extension yielding hybrid area at least one at $P$ must select $UV$. Indeed, both $U,V$ beat $P$ throughout $x+y>999/1000$ in the unit square. Selection of either $PU$ or $PV$ would also delete area there. However, the two selected neighbors $T,U$ at $V$ violate the [angular test](../../a07/wedges.md). With $(x,y)=U-V$ and $c=x^2+y^2$ the two bisectors intersect strictly inside the radius-$1/\sqrt2$ disk, at displacement $(1/2,(c-x)/(2y))$ from $V$, and
$$
 W=\frac{2c-(1+c)x}{8y}=\frac{1448663077}{8192000000}
 <\frac{177}{1000}<\frac{\arccos(x/\sqrt c)}{2\pi}.
$$
For the last comparison use $2\pi(177/1000)<1113/1000$ and the degree-six cosine lower polynomial there. Run `venv/bin/python -B sprint/a46/hybrid/wedge.py` for rational verification. This rules out combining the pointwise hybrid target with the original requirement on **every pair** of selected neighbors by adding edges alone. It leaves open regrouping corners and changing the originally selected edges.
