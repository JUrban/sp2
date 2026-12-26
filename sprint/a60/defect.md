# Quantitative defect at squared cutoff 1.2499

Take the hypotheses and notation of [the independent-grid theorem](signs.md). Use a surviving family $F'$ selected as there, and the assignment of [the stable-family lemma](stable.md). Let $n$ count the **original** sites incident to any far relevant pair. All other terms on the right below are measured on $F'$, using $m$ for its retained multiplicity and $U'$ for its disk union. Write $\mathcal L$ for the sum of short squared excesses, $e_p^0$ for the noncritical angular slack, $t$ for the larger normalization error of a matched pair and $n_0$ for the number of unmatched critical triangles. We have
$$
\begin{split}
 2|U|-|F|\ \ge\ 
 &4\cdot10^{-24}n+
 10^{-29}\mathcal L+
 10^{-3}\sum_p e_p^0+
 5\cdot10^{-5}\sum_{\rm pairs} t\\
 &+10^{-28} n_0+ .1\int_{U'}(2-m).
\end{split}
\tag{D}
$$
With $W_0$ an outer square containing $U$, one may replace $U$ on the left and $U'$ in the integral by $W_0$. This follows immediately since $U'\subseteq U$, but one must pay attention to the region $U\setminus U'$ when making this substitution. Here is a proof accounting for that region as well.

Use $V=U$ or $W_0$, and $\mu_V=\sum_{p\in F'}g_p\delta_p+(2\mathbf1_V-m)\,dA$ in place of $\mu$ in [the stable-family lemma](stable.md). The mass has increased by $2|V\setminus U'|$. There are at most $b\le 20400\cdot10^{-32} n$ deleted sites. The same proof gives
$$
 2|V|-|F|\ge .45\mu_V(\mathbb R^2)-b,
 \qquad 2|V|-|F|\ge10^{-23} n.
$$
Average these bounds to retain $4\cdot10^{-24}n+.2\mu_V(\mathbb R^2)$. Every unmatched critical triangle, even one which is not strong, has mass at least $10^{-18}$ in the radius-five disk about its base midpoint. For a nonstrong triangle this follows from either its positive atom or its missed disk. As in the stable-family lemma these disks have overlap at most $30^6$. Thus $.1\mu_V(\mathbb R^2)$ pays at least $1.3\cdot10^{-28} n_0$. Another $.1\mu_V(\mathbb R^2)$ pays $.002\sum_p e_p^0+10^{-4}\sum t+.1\int_V(2-m)$ by the definitions and $\beta>.04$.

It remains to charge the short edges. Each short edge incident to a critical triangle as base can be paid by that triangle. Use the bound $5t$ on base squared excess for each of the two triangles in a matched pair, and $1/4$ on each unmatched triangle. Allocate every remaining short edge to one endpoint. If there is a negative block, a noncritical group or an ungrouped mixed gap there, the angular slack is at least $10^{-8}/3$, by the [enlarged checks](ledger.md#angular-estimate-with-transfers-kept-explicit). This pays the sum of its allocated excesses up to a factor $4\cdot10^9$, since there are fewer than 50 edges there and each contributes at most $1/4$. Otherwise each such edge borders only a circular gap, a short-short corner or a short-diagonal corner, where the spare width is at least $.4$ times its squared excess by [the short-corner estimates](variable.md#3-accounting-with-all-diagonal-cuts). Even paying for each edge separately with the total site slack suffices with the same factor. Thus
$$
 \mathcal L\le10\sum t + n_0/4 +4\cdot10^9\sum_p e_p^0.
$$
This proves (D), including the padded-square variant, with the integral even over $V$.

## Equality

The [two families and the patch stability estimate](equality.md) hold unchanged for the theorem of [signs.md](signs.md) at $e=10^{-34}$. In the two-grid description the tolerance is measured in the common layer frame. Here is the full change to the proof.

Use the right side of (D) on a padded square as a measure, with atoms for the far sites placed on their original positions. All deleted sites are among these. Thus on any sequence with mass tending to zero in every fixed disk around a moving center, eventually no site in such a disk has been deleted. In particular eventual relevance tests on each bounded patch use precisely the original sites, enlarging the patch by two if necessary. The other five defects still imply the limiting sectors by the same argument. Each matched pair is strong, with the exact class data and relative shifts in its limit by (D). The stable signs decide the actual assignment in every chart, even when the thresholds or phases vary along the sequence. Discrete choices among finitely many local possibilities can still be fixed along a subsequence.

In item 3 of [the limiting argument](equality.md#defect-and-limiting-patterns) use projected distances strictly below $\sqrt{1.2499}$ in place of $1.2$. The same relevance argument applies and every such pair is a link for large indices. This is sufficient throughout the propagation proof, which uses this fact at distances one and at most $1/\sqrt2$. Conversely each of the two families already satisfies the condition on all the relevant pairs up to $1.2$, so the extremizers remain sharp. The patch estimate follows by the same integration argument.

For the periodic assertion one can avoid assuming the auxiliary choices are periodic. A far relevant pair would repeat on a planar lattice and give positive mean defect by (D), so none exists. All relevant pairs now use the first sign rule, invariant under translations. There are no deletions. The local rounding data on links and all matching tests are likewise translation invariant, since they use only differences. Thus the same periodicity argument as in [the earlier proof](equality.md) applies. Finally a nonempty finite family has strict inequality. If it has a far site this follows from (D), and otherwise a uniquely exposed extreme disk supplies positive missed area.
