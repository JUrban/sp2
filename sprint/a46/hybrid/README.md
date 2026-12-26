# The hybrid rank test fails at a single site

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
