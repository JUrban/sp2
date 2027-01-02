# Ground states with positions and masses free

[Eight-page draft](free.pdf) · [LaTeX](free.tex) · [Plan](plan.md) · [Global estimates](../README.md) · [Ordinary packing and the clipping tests](../level/README.md)

Consider the stronger smooth energy conjecture. Maximize twice the total mass minus the energy divided by $45/128$, per volume. Write $\rho_*$ for this supremum over periodic patterns. The [counterexample](scans/README.md) disproves $\rho_*=1/16$ in the free setting. The proved range now is $(1/16)/0.88<\rho_*\le5/36$. This upper bound for the free problem is weaker than the [direct sphere packing estimate](../../../../../tapered/README.md).

**If there is any ordinary packing improvement**, there is a positive weighted pattern with density of mass above $1/16$ satisfying all of Theorem 1. No finite changes of any positions, weights or number of sites improve its score. Some consequences follow.

* The cardinal field is at least $45/128$ everywhere, with prescribed value and zero gradient at each site.
* The sites have positive spacing and cover by balls of radius strictly below two. We can require strict positive definiteness on every finite mass block. A second inequality couples mass changes and motions.
* The mass discrepancy on **any** finite union of unit grid cubes is bounded by an absolute multiple of the exposed surface area. This gives a partition into regions with volume proportional to each mass and uniformly bounded distance to the associated site.
* The pressure tensor on every cube of side $R$ is within $O(R^{-1/2})$ of $-(45/128)\rho_* I$ per volume.

The proof uses the [two global minorants](../README.md). It does not show that the weighted pattern is itself separated by two.

## A numerical attempt to break the conjecture

[Experiment](polar.py) · [Output](polar.log)

Use the [256-label group](../../../../../uniqueness/torus/README.md), multiplying all squared distances by $a$. Each label has the Barnes–Wall shell counts. The total counts on the reciprocal lattice at square $j$ are the Barnes–Wall counts at $2j$. Subtract the counts on the zero label, then divide the even remainder by 135 and the odd remainder by 120 to get the counts per label of each kind. Add the common-mass energies and normalize by the conjectured sharp value. The computation uses the first 63 squared lengths before rescaling and numerical Laplace quadrature. Run with the virtual environment including SciPy, NumPy, mpmath and python-flint, keeping the project paths.

* On the step 0.001 from 0.8 through 2.5, also testing $4/3$, the real nine-label code scored at least about 1.074. A single label and all labels gave minima 1 as expected.
* On the formal data with ten labels, the minimum was about 0.966. With the stronger four-point optimum of about 9.52 labels the minimum rose to 1.016. Only the rows with 1, 9 and 256 labels are configurations.

The numerical minima are diagnostics only. At $4/3$ the failure for the ten-label example already follows from the sign of the kernel on all allowed distances and the formal density excess.
