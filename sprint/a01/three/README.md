# Four or five distinct frames on a three-dimensional block

Use the [line argument](../../lead/line/README.md) with one independently rotating block of dimension three and ten fully aligned axes, for five $D_{13}$ layers spanning less than $1/2$. Frame equivalence in the block means equality up to signed permutation. Here we exclude the multiplicity types $1+1+1+1+1$ and $2+1+1+1$.

Use the [three-dimensional estimate](../../lead/line/three.md) and [planar rotation argument](../../a46/rotation.md) for the cost of differing axes, in units of four times squared distance between the shifted integer grids.

* If the two block frames share an axis, charge $2/5$ for the remaining plane.
* For a denominator-three change of frame, charge $11/9$, using the classification up to signed permutations by $I-2J/3$ where $J$ is the all-ones matrix.
* For every other change with no shared axis, charge $5/6$.

In the line argument choose the common parameter $c=11/9<3$. Each of the ten pairs needs a total cost of at least eight. The ten aligned axes and the height contribute at most $11\cdot6=66$. Thus the block must contribute **at least fourteen**. Each shared axis contributes at most one per pair, and at most $\lfloor k^2/4\rfloor$ among $k$ layers sharing that axis. Both statements follow from $w_c(t)\le t$ and the semicircle cut.

**Five distinct frames.** Every pair costs at most $7/5$, so all ten must attain that value. In particular every pair shares an axis. Three distinct frames which pairwise share axes must all share the same one. Otherwise their three shared lines are pairwise orthogonal, forcing each frame to equal that same triple of lines. On the common axis of such a triple the three pair costs sum to at most two, which is a contradiction.

**One repeated frame.** Call the repeated frame $X$. Start with three units for the pair within $X$, and $7/5$ for each of the three pairs among the singletons. Classify each singleton by its relation to $X$. The two pairs linking it to $X$ together cost at most $22/9$ in the denominator-three case and at most $5/3$ for another change without a shared axis.

If a singleton shares an axis with $X$, its two pairs have nominal cost at most $14/5$. We can deduct one from this bound for **each** such singleton, using the following joint estimate. For a fixed axis of $X$ shared by $r$ singletons, the nominal bounds include one unit per pair on this axis among those $2+r$ sites. Replace these units by the cut bound. The saving is
$$
 \binom{2+r}{2}-\left\lfloor (2+r)^2/4\right\rfloor\ge r,
 \qquad r=1,2,3.
$$
Savings on different axes use separate terms. The deduction therefore gives an effective bound of $9/5$ per singleton sharing an axis with $X$.

If at most two singletons have denominator three relative to $X$, the total is at most
$$ 3+3(7/5)+2(22/9)+9/5=125/9<14. $$
Otherwise, in coordinates of $X$ the three frames can be written as $H_v=I-2vv^T/3$, for sign vectors $v\in\{\pm1\}^3$ distinct up to sign. Indeed left signed permutations in the classification can be moved to the right by conjugation. For two of them
$$
 9H_v^TH_w=9I-6vv^T-6ww^T+4(v^Tw)vw^T.
$$
Since $v^Tw=\pm1$, no entry on the right vanishes modulo three. Thus the relative frame has denominator nine and no shared axis. Each pair of singletons now costs at most $5/6$, giving
$$ 3+3(22/9)+3(5/6)=77/6<14. $$
This finishes both cases.
