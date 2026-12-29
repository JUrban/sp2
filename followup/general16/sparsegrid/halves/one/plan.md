# Single distance five on the reciprocal grid

29 December, 04:46 UTC. Complete the exceptional rank-four case of [the shared-coordinate proof](../halves.pdf). Keep the separation assumption and forbid only squared distance five. The [four-root certificate](../rank4/check.log) and its [two extra inequalities](../rank4/notes.md) suggest an effective test. The uniform linear combination of rows indexed by inner roots that I tried loses too much when those roots are orthogonal with different labels.

## Split by the larger projection

In the two blocks of eight coordinates for the exceptional case, split the inner roots into $P_i$ by their supporting block. An outer point has one block of squared norm two and the other of squared norm one. Assign each point to the former. Write $Y_i$ for the assigned set. Try to prove
$$
                 16 |P_i|+|Y_i|\le256.
$$
Only use the $P_i$ in that block if they are nonempty. This deliberately forgets cross conditions between the blocks. A given projection of $Y_i$ occurs at most twice, by separation and the unit norm of the remaining projection. There are 1920 possible projections.

Fifteen orthogonal coordinate systems preserve the two blocks. For each of their signed unit axes in block $i$, apply the three types of row from the four-root calculation to just $Y_i$. All coefficients use only the larger projection. Whenever all $P_i$ are integral in some system, sum its sixteen capacities. The only possible loss comes from pure half words of $Y_i$ in that system. If one occurs then the roots of $P_i$ there are disjoint signed pairs. This leaves only cases of at most four such pairs. If $P_i$ is empty, choose a system in which three of the other roots are integral. Such an invisible point would have unit projection in their block and product $-1$ with each. Cauchy and the nonpositive products among those roots exclude it.

## Finite part

If $P_i$ has label rank four, first normalize any basis of four labels. The 9984 admissible root choices on one block reduce to seven representatives. Add all possible further roots with pairwise nonpositive products. Stop an extension if it has no compatible projection. A simple count using the fifteen individual systems reduces this list to 65910 sets. For all but eight, another coordinate change makes every member a half-sign word. Reduce further by affine permutations of the eight indices and even sign flips. This leaves 2077 tests plus nine for the disjoint signed pairs. Solve the resulting linear problems, convert the multipliers to integers and check the whole count again independently of the optimizer.

The application to general packings still requires a way of forcing or approximating such a grid and controlling odd pairs. The immediate consequence sought here is to remove seven entirely from the hypotheses on the full grid.
