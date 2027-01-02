# Can a finite change detect the critical packing coefficient?

**[Extension to infinitely many displacements](tails/README.md)** under summable mismatch with at least two unbounded directions. Both signs of the coefficient are included again.

[Thirteen-page paper](hard.pdf) · [LaTeX](hard.tex) · [Plan](plan.md) · [Global inequality for the matrix](../README.md) · [Local stability](../../elastic/full/README.md)

Use minimum distance two. Let $K=-C$ on all pairs of distinct sites, where $C$ is the [signed cardinal function](../../../cardinal.pdf), and set $K(0)=0$. This gives a nonnegative interaction, zero exactly at even squared distances. Consider
$$
 \sum_{x\ \mathrm{in\ cell}}(2b_x-b_x^2)
  +\lambda\sum_{x\ \mathrm{in\ cell}}\sum_y b_x b_y K(y-x)\le V/16
$$
for arbitrary periodic packings, nonnegative periodic weights and common cell volume $V$. At $\lambda=0$ this is exactly ordinary sphere packing. Positive coefficients favor departures from even squared distances. Negative coefficients penalize them.

**One critical number.** The range of valid coefficients has a finite upper endpoint $t_\infty\le128/45$ and includes the endpoint. Its sign is **unknown**. A negative value would imply a genuine packing beating Barnes–Wall. A strictly positive one is equivalent to linear stability on all periodic packings, with a price for local mismatch to the exact reference family. Zero would prove ordinary optimality without such stability.

**The two-copy theorem.** Start on any periodic even optimum, including nonlattices. Change finitely many positions, permitting additions or deletions. Optimize weights on every site, even arbitrarily far away. At any nonzero coefficient in the paper, if a genuine change has zero gain, two distant copies have *positive* gain. This also applies to changes finite modulo an arbitrary group of common periods of rank below sixteen. The improved packing is for the weighted objective. The proof does not work at zero.

**Strict descent.** Take the least coefficient $t_N$ at which a change adding at most $N$ genuinely new positions can break even. We allow at most $N$ orbits in the version with periods. When finite this coefficient is attained. If nonzero and finite, then $t_{2N}<t_N$. The decreasing limit is $t_\infty$ whether using the full set of changes or just finite modifications of Barnes–Wall. It is the limit whose sign matters. For the latter tests $t_{5521}>1/5324$ by the earlier [replacement theorem](../../../../../replace/README.md).

## What to check

* The exact power of the tail on page six comes from the first two cancellations in a modular expansion. The extra power of the distance in the middle term on pages seven and eight comes from summing over a tube whose width grows as the square root of the separation of the two edits.
* At repulsive coefficients some optimal weights can vanish. Use the clipped scalar maximum in equation (1.2). The argument on the 136 even classes of the [reciprocal grid](../../../../../sparsegrid/even/README.md) is needed when every new point has even squared distance to all the old points.
* The compactness argument includes period subgroups which lose rank in a sequence and cancellations of limiting additions and deletions. A quantitative displacement gap follows from the [triangle inequality](../../elastic/star/README.md).
* All estimates here are analytical, using earlier inputs. The threshold is defined for actual packings. We have no sign argument for the unrestricted problem. External review is still needed.
