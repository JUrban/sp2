# Upper bound and a moment obstruction for arbitrary D13 layer orientations

At separation $\sqrt2$, consider independently translated and rotated complete $D_{13}$ layers over a line. The upper number density in dimension 14 is at most $4\sqrt2$. The [half-grid bundled construction](../geometry/unions.md) has number density four. The bound here leaves a gap for arbitrary orientations and offsets.

## Reusing the exact four-gap inequality

For five consecutive occurrences, write $E=\sum_{a<b}g_{ab}^2$ for the sum of ten squared projected distances. We claim $E\ge1/2$. Suppose otherwise, so each projected squared gap is less than $1/2$ and every pair requires internal squared distance greater than $3/2$. Apply the [five-frame proof](../geometry/line13/README.md), where the pairwise rounding budget uses only the threshold $6/5$. That proof bounds the axis-pair count $\sum_{\rm axes}\lfloor m/2\rfloor$ by twice the internal dimension, here 26. The five-frame budget therefore yields

$$20-E\le10\cdot13/8+26/8=39/2,$$

contrary to $E<1/2$.

Multiply the consecutive gaps by $\sqrt8$ and cap them at one. In an uncut four-gap window the normalized sum of ten squared distances is at least four, and in a cut window some capped gap of one belongs to at least four of the ten distances. Therefore the exact [four-gap certificate](../geometry/line13/README.md) applies unchanged. Its bounded potential telescopes, giving at most $4\sqrt8$ occurrences per unit length asymptotically. Each layer has number density $1/2$, and the rotated fundamental-cell boundary bound is uniform. Hence the full upper number density is at most $4\sqrt2$.

## Consecutive-window moment inequalities alone cannot certify density four

For common orientations, the torus coordinate-circle estimate gives, for any $n$ occurrences whose span is strictly less than one,

$$\sum_{a<b}g_{ab}^2\ge n(n-1)-\frac{13}{4}\lfloor n^2/4\rfloor. \tag{1}$$

In fact, each pair has squared torus distance greater than one and hence sum of absolute coordinatewise rounding residuals at least twice the squared distance, as in the [line theorem](d8-line-fibers.md). A uniform half-circle cut separates a pair with probability twice its circular distance and separates at most $\lfloor n^2/4\rfloor$ pairs on each coordinate. Summation gives (1).

The full collection of inequalities (1), even over arbitrary subsets with span below one, cannot imply the sharp density four. To see this, take the hypothetical multiset of projected heights with three occurrences at each point of $(4/11)\mathbb Z$. Any subset of span below one occupies at most three consecutive heights. If its numbers at these heights are $a,b,c$, each between zero and three, its sum of squared distances is $(16/121)(ab+bc+4ac)$. The exact minima of $ab+bc+4ac$ for each feasible cardinality are

| Cardinality | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Minimum | 0 | 0 | 3 | 6 | 9 | 24 | 39 | 54 |

These follow by checking $a,b,c\in\{0,1,2,3\}$ and also apply if an intermediate height is empty. Multiplying by $16/121$ gives at least the right side of (1) in every case. The same multiset satisfies the unrestricted-span five-occurrence inequality $E\ge1/2$ above, since five occurrences require at least two occupied heights and their smallest possible energy is $6\cdot16/121$. Nevertheless its projected number density is $33/4$, corresponding formally to full density $33/8>4$.

This is a counterexample to proving the desired sharp density from these projected moment inequalities alone. It does not assert the existence of torus shifts that realize the multiset. If neighboring triples of shifts could realize it, their squared torus distances across different heights would all have to be at least $2-16/121=226/121$, even though each triple at a single height already has internal distances squared at least two. This isolates an additional geometric constraint that a sharper calculation can use.
