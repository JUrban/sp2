# Slicing down to the independent-block theorem

For $k=1,2$, consider full $D_{13+k}$ layers over a line, at separation $\sqrt2$. Allow arbitrary shifts, repeated heights and independent frame choices under the following local condition. In any $4\cdot2^k+1$ occurrences of height span less than $1/2$, there are $k$ shared internal coordinate lines and the remaining thirteen dimensions admit the [independent block decomposition through dimension four](../blocks.md). On the $k$ shared coordinates there are at most $2^k$ distinct shift vectors modulo $\mathbb Z^k$.

**Corollary.** The sharp upper number densities are **eight in 15D** and **sixteen in 16D**. In particular shifts in the shared coordinates may lie on a translated half-grid. There is no restriction on the other thirteen shift coordinates.

Indeed five occurrences have the same shift vector modulo $\mathbb Z^k$ in those coordinates. Fix a representative of that vector and slice the five layers there. On each, the fixed coordinates select a prescribed integer vector in the layer's frame. The remaining integer coordinates therefore have prescribed total parity. They give a translate of $D_{13}$ even if that parity is odd. This yields five disjoint full $D_{13}$ layers at the original heights and separation, contradicting [the fourteen-dimensional theorem](../blocks.md). Thus any half-open interval of length $1/2$ has at most $4\cdot2^k$ layers. Counting with covolume two and using the [common-frame half-grid examples](../../../../geometry/unions.md#layer-extension-with-a-common-grid-in-dimensions-1416) gives both assertions.

## Perturbed slices

The same proof allows nonconstant shared coordinates if the heights have enough slack. Partition the occurrences into at most $2^k$ classes. Within each one choose consistent representatives $r_i\in\mathbb R^k$ of the shared coordinates modulo $\mathbb Z^k$. For a class containing at least five occurrences it suffices to find five ordered so that
$$
 \sum_{i=1}^{4}\sqrt{(h_{i+1}-h_i)^2+\|r_{i+1}-r_i\|^2}<1/2 .
$$
Slice each layer at its own $r_i$ and give the resulting layers artificial heights equal to the partial sums of these lengths, starting with zero. By the triangle inequality every new height difference dominates the original distance in the omitted coordinates and height together. The separation is preserved and the independent-block theorem again gives a contradiction.

For example, if the height span of any such local window is at most $1/2-\eta$ for a fixed $\eta>0$, shifts in the $k$ shared coordinates may be within Euclidean distance strictly below $\eta/8$ of a translated half-grid. Group by the half-grid residue and order by height. The four additional contributions from changes of $r_i$ sum to less than $\eta$. This applies in particular to heights on a grid of step $1/(2m)$ with integer $m\ge1$, taking $\eta=1/(2m)$. The sharp examples still qualify.

