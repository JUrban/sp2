# Any hyperplane reflection, any translation

29 December, 11:13 UTC. The [small-rotation result](../match/README.md) suggests seeking a common partition by another method. For $R=I-2vv^T$ with $v$ unit, it is enough to sum to one on $L$ using weights invariant under $R$. Require no smoothness.

## A partition from intervals

On each line in direction $v$ place an interval about the projection of a site $x\in L$ on the line. Require the whole interval to stay at distance strictly below two from $x$. To continue to the right from $p$, choose a conflict $x$ with $(x-p)\cdot v>0$ using the [hull theorem](../hull/README.md). Place the interval from $p$ to $p+2v((x-p)\cdot v)$. The endpoints are equidistant from $x$. Tile the line in both directions. On the interval give the site $x$ weight one, half at the endpoints. Each site therefore receives an even function around its projection. If the direction has no nonzero lattice vector, parallel lines modulo translations by $L$ admit independent choices. By taking translates this gives $K$ with $K(Ru)=K(u)$ summing to one on $L$. Hence it sums to one also on $RL$. Only finitely many lines need be considered for finite sets of centers. Force any specified conflict into the support by starting the tiling with a suitable interval.

## Uniformity

Keep endpoints at distance at least $\delta$ from $L$. Away from a fixed small neighborhood of $L$, the hull theorem gives a uniform radius margin and forward projection. By separation the next endpoint then also avoids a ball of fixed radius about each site except possibly the chosen site, and distance to that one is unchanged.

Near zero write $p=d u$. When $u\cdot v<0$ one may first use the site zero, after which the sign switches. For $u\cdot v\ge0$ find a contact $s$ with
$$s\cdot u>0,\qquad s\cdot v>0,\qquad 2(s\cdot v)v\notin L.$$
For a direction containing a primitive lattice vector of length $b$ use weights $t(t^2-b^2/4)^2$ at the contacts with $t=s\cdot v>0$. These kill returns to the first nonzero site on the line. A further return can only be at a parallel contact, which can be discarded. The remaining weighted sum is parallel to $v$ by the 7-design. If every remaining contact is orthogonal to a given unit $w\perp v$, the moment ratio $\sum t^4(s\cdot w)^2/\sum t^2(s\cdot w)^2$ is at least one, in contradiction with $3/5$. This proves the claim. Compactness makes the three margins uniform. Use the same argument without the weight factor when the line has no lattice vector. Thus each endpoint avoids the small balls and at most two steps are needed for uniform progress. A possible short step via zero preserves distance to the lattice. Now pass to limits from irrational directions for finite sets.

## Strict loss

In a finite tie the forced-edge property keeps all edges a fixed distance below radius two inside the tied sets. On either side of the graph use the phase $\Phi(p)=R(p-t)-p$ for the physical position $p$. For an edge from $p$ to $q$ its label is $s=R(y-t)-x\in L$ where $x\in L$ and $y\in t+RL$ are its endpoints. Then $|s-\Phi(p)|=|p-q|$ and $(s-\Phi(p))\cdot v=(p-q)\cdot v$. Thus the interval rule at phase $\Phi(p)$ gives exactly $\Phi(q)$ as the next endpoint, decreasing physical projection. Any vertex far enough from coincidences belongs to an infinite component. The remaining finite movement is excluded by [the energy lemma](../match/match.pdf#page=8).
