# Finite changes of Barnes–Wall

Let $B$ be the Barnes–Wall lattice of minimum length two. For $E$ any finite set of points off $B$ at mutual distances at least two, put
$$
D=N(E)=\{b\in B:\operatorname{dist}(b,E)<2\}.
$$
The general density conjecture is equivalent to $|D|\ge|E|$ for all such $E$.

Indeed if $E$ is a counterexample, take a large integer $q$ such that different $qB$ translates of the changed region are more than four apart. Periodic repetition of the change then improves the density. Conversely a denser packing has arbitrarily large balls with center count exceeding the number of $B$ sites in the ball of radius enlarged by two. This follows from the uniform $O(R^{15})$ lattice boundary error and a fixed positive density increment along a sequence. Discard coincident sites from both counts. They cannot conflict with other new centers. The remaining insertions contradict the inequality.

In particular, one can work with an inclusion-minimal counterexample. Then $|E|=|D|+1$, every deletion has at least two conflicts, and the bipartite graph on $E,D$ is connected. These follow by omitting one insertion at a time or splitting by components. After omitting **any** one insertion the remaining ones match bijectively to the deletions by Hall's theorem. For each integer $m$ the question with $|D|\le m$ is decidable in principle by finite search and quantifier elimination. The connected example has bounded diameter and can be translated so that one deletion is at zero.

## Proposed tests

1. How many sites can one insertion use? The row of least obvious cost is a point in the reciprocal lattice $G$ at squared distance two from $B$. It has 32 conflicts in an orthogonal frame. A point at squared distance three has 512. Use the nearest point of $G$ to prove uniform lower bounds away from those holes by low moments. Retain the distinction between the two types. Two inserted orthoplexes share at most two conflicts, by projection onto the direction of their center difference.
2. Seek inequalities charging many insertions simultaneously, including the cost of the boundary. The Fourier tests for asymptotic density have known obstructions for Barnes–Wall. A finite comparison can use the actual locations of all deletions and the integrality of their number. The main danger in ignoring the matching is a trial set of points nearly coincident with the deleted centers.
3. For $p>0$ the two lists of distances to the opposite set truncated at one, counted with their $p$th powers, still differ in sum by exactly $|E|-|D|$. This follows by the unique matching of pairs closer than one. Try weighted operators between the lists, or combine a bound for separated replacements with a propagation cost for near coincidences. Finite tests alone would not prove the conjecture without uniform control at all sizes.
