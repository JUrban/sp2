# What if some positive Fourier cost is needed?

[13-page draft](critical.pdf) · [LaTeX](critical.tex) · [Original plan](plan.md) · [Sharp interactions](../README.md) · [Varying orientations](../turn/README.md)

Use the signed cardinal function $C$, the banded modular kernel $M$ with $M(0)=1$, and $c=45/128$. For any periodic positive masses write $H[\mu]$ for the ordered pair interaction including the diagonal, $B$ for the sum of squared atom masses, $m$ for total mass and $V$ for volume per cell. Let $t_*$ be the least $t\ge0$ making
$$
         (C+tM)[\mu]-(1-c)B \ \ge\ 16(c+t)m^2/V
$$
universal. It is finite. **[The new counterexample](../../free/scans/README.md) proves $t_*>0.257$.** Its nearest pairs are too short for ordinary packing. The transition conclusions below now apply unconditionally, subject to independent review.

## Consequences of positive least cost

1. **Unbounded number of changed sites.** One can compute $t_*$ as a supremum of a ratio evaluated on finite changes to any one reference. For every fixed $N$ the supremum using at most $N$ locations would be strictly smaller, no matter how far apart the changes. This leaves open a negative cost at $t=0$ on finitely many sites. The conclusion concerns approaching the full critical value.
2. **Another optimal state.** At $t_*$ the reference ground states would coexist with a nonreference state admitting no finite improvement. It has mass density exactly $1/16$, up to a uniform boundary discrepancy on every cube. Its spacing need not be two. It cannot differ from a reference at just finitely many locations.
3. **Two possibilities.** Reparametrize by $a=t/(c+t)$. If the convex optimum has a corner at the transition, some stationary ground state law sees a fixed local deviation at positive frequency. If the derivative vanishes, all critical ground states have uniform upper density zero for every fixed deviation. The new state must then exhibit sparse deviations.

## Review points

* The large-radius factor in $M$ is $r^{-15/2} e^{-\pi r}$ times a constant and a sine. The field and its first derivative at distant sites determine a finite change uniquely. At the positive transition this rules out every exact finite change of zero cost.
* For a bounded number of changed locations, optimize the final masses first. Split into clusters that recede from each other. In each cluster merging positive coincident limiting masses can only improve the score, strictly. The mass equation rules out disappearing positive sites and the earlier local stability theorem rules out remaining small moves.
* The varying-orientation theorem is needed for torus maximizers whose every pointed limit could otherwise be a reference with a different orientation. All statements are analytical and subject to independent review.

**Stronger restrictions on a competing state.** The [residue proof](residue/README.md) permits all original weights to vary freely, with the number of new locations fixed. The [cone proof](residue/cone/README.md) rules out exterior stationarity even when locations change on an infinite region of arbitrary opening strictly below a half-space.
