# Arbitrarily many exterior tests

At 18:01 UTC, December 31. Continue the [four-site argument](../faces/faces.pdf) with first selected dimension $m=3,4,5,6$. Keep the threshold $15.995$. Among the $m$ independent exterior tests, let $g$ have independent restrictions on the even part. Thus $s=\dim C\ge m$ and $H$ has dimension $h\ge m-g$, by restricting the functions with vanishing linear part on $T$ to $B/L$. Also $t\le h$.

## When all characters are aligned

For $g=0$ we have $C\subset T'$, $2P\subset L$. For the inner selection use the same price lists and avoidance test, replacing the number $2^{8-t}$ of labels per word by $2^{8-h}$, since $\dim T\le8-(h-t)$. Any independent adjacent differences mod $T'$ avoid $C$ in their span so the remaining phase factor is $(3/4)^m$ at each word. Further improvements are as follows.

* Take the class of $X\cap L$ as origin. Its mass is at least $A$, which is greater than seven by the crude two rejection bounds $1+m/2$ and $3/4+8/2$. Sites exterior to $X$ fractional to this origin have total mass at most $1/(4A)<.036$ by the class estimate, and all others have total mass at most $m/2$ by the common-zero price bound. In fact $A\ge15.995-4-4.75=7.245$ so use $.035$. If a fractional exterior site occurs at all, one of the $m$ factors $3/4$ in the avoidance test improves to $1/2$. The numerical prices force $A>40/3$, impossible by the anisotropic test in the four-site paper.
* Hence $F\ge15.995-m/2$. If $h=m$, every inner rejection sees some exterior site at fractional squared distance, by rank on $H$. This gives an extra factor of $1/2$ on the ordinary mass cap $2^{-k_j}$ for every such rejection. Indeed shifts by $4v$ preserve all prior binary conditions while toggling the fractional squared distance by two for a suitable shift. Thus the entire debit in the inner price test halves. At $h>m$ use the regular debit. Preliminary calculations with the smaller word counts give $R\le9/8,1/2,5/32$ at $m=3,4,5$ respectively and exclude $m=6$, always $A>40/3$.
* Every aligned site exterior to $X$ has at least half its root steps into $L$ unpaired. For an incompatible witness in $X$, the two destinations in $L$ of opposite directions have integral squared distances to the witness summing to an odd integer. An opposite pair at a vacancy requires the vacancy at odd squared distance to that witness by the sum-of-residues identity. This improves the exterior cost from $1/2$ to $7/12$ and hence $B_3$ to $R+5Z/4+.015$.
* In the exceptional checkerboard case $p=0$, a regular $p=1/2$ exterior site sends at least half unpaired on each half, since the two destinations in the preceding test are in the same half. For a $p=15/32$ exterior site the exceptional site is an incompatible witness, so every step into the half even to the exceptional site is unpaired. The half bound is thus $1549/256+8+2R/3+17Z/24+(1/96+7/24)/(A-8)$. Even at $m=5$ this is below $15.983$. At $m=3,4$ the margins are larger.
* Every remaining character has detected fraction at least $3/8$. Thus the mass even to every inner rejection and every exterior site is at least $A-(8/3)(R+5Z/4+.015)$. But it lies on a single coset of an index at least $2^{h+m}$ sublattice in $L$. This should give the contradiction at every $m\ge3$ (verify margins).

Next, take $g>0$. On $X\cap L$ a fractional witness halves the per-label cap even if the corresponding $c_y$ is in the span of adjacent differences. For larger $g$ also use all the rotating masses simultaneously. Each active direction sees half the characters in their span, so it is important to treat highly unbalanced group masses.
## Simultaneous pair bound

At 18:02 UTC. For any subset of the rotating characters of rank $k$, let $D_i$ denote their individual masses and let $d_r$ sum the masses of those detected by a root $r$. The pair estimate and a weighted sum of the half charges give
$$
      \sum_i D_i(Ap_i/2-B_2)\le 1-2^{-k}.
$$
Indeed $d_r U_r\ge A d_r-2$ at directions within the detected union, and the union has weighted fraction at most $1-2^{-k}$ by nonnegative character sums of the root measure. This works even when the groups are unbalanced.

For low-$p$ groups the cut gives a lower bound $l$ on the fractional mass $v_y$ in the accepted part seen by each witness. Order the classes in the accepted part by decreasing mass and assign each witness to the earliest fractional class. Use the class product bound there, multiplying by at most $2^{s_y-1}$ for the size of the witness's neighborhood. Except for the first group each class has at most $2^{s_x-1}$ witnesses assigned, counted in classes. Thus each group contributes at most $1/4$ to $\sum_y v_y\operatorname{mass}(y)$ except possibly $3/8$ for the first. The number of groups is at most $g+1$. Alternatively price the first group by $1/(4a)$, using the mass on the heaviest class.
## Conditional prices with rotation

At 18:15 UTC. [The simultaneous count and the aligned case](aligned.pdf) are proved. [Seven arithmetic steps](twelve.pdf) exclude polar rank twelve. Hence $3\le m\le r\le5$, $1\le g\le m$. Write $c=\dim(H\cap G)$, then $h-c\ge m-g$ since the space $C\cap T'$ annihilates $G$ and pairs in rank $m-g$ with $H$.

When the exterior functions have a common zero on the affine span of the inner acceptances, every rejected inner label compatible with all exterior sites has its $H$-character in a fixed subspace of dimension $h-m+g$. Hence at most $h-m+g+u$ price groups can have representatives of this kind, or none if $h=m-g$. Here $u=1$ without a universal inner label and is zero otherwise. Tie-break in favor of these representatives at equal price. All other groups pay half their usual debit, by the high-bit argument (if one of their members has no fraction it has larger $k$).

More generally for bounds on $A$, use $h$ chart coordinates from inner rejections with slope basis of $H$, including those whose avoidance is required. Also choose $g$ rotating bits of actual witnesses spanning $G$. On a label let $i$ independent odd differences project to independent vectors modulo $G$, another $j$ be independent together with them modulo $T'$, and $k$ independent rotating bits have value one. Then the label mass is at most
$$
     (3/4)^s(1/2)^i(2/3)^{j+k},\qquad s=\dim C\ge r.
$$
The odd differences cost $2^{-i-j}$ and every independent fractional bit costs $1/2$ even when already covered by an odd constraint. At most $j+k$ of the $s$ remaining phase factors $3/4$ are lost. For the other $s-j-k$ characters one can choose reductions independent modulo the odd and fractional spans, giving independent four-valued residues; impose the high bits of the fractional characters last.

To avoid the first $a$ price representatives, let $b$ be the dimension of their linear span intersected with $G$. Allow every possible $b$. Condition the $a$ bits to zero and take $h-a-c+b$ remaining rejection coordinates independent modulo that span and $G$. Also take $g-c$ rotating coordinates independent modulo $H$. This leaves $c-b$ of each kind with a common space of linear bits conditional on the previous choices. The two words run over an affine permutation of each other and the average product of the remaining factors $(2/3)^{\mathrm{wt}}$ is at most $(13/18)^{c-b}$ by Cauchy. With no universal label reduce the all-zero rejection word to $2/3$ (to $1/2$ for $c=0$); it is still of highest weight, so rearrangement gives the same estimate with the corresponding subtraction. The script in scratch uses
$$
  A_{\rm avoid}\le 2^{8-a}(3/4)^s(5/6)^{g-c}
    ((13/18)^{c-b}(3/4)^{h-a-c+b}-u e\,2^{a-h})
$$
with $e=1/3$ or $1/2$ respectively. Also take the minimum with the coset bound [in the twelve-bit draft](twelve.pdf) using $b_{\rm group}\ge \max(2r,s+h+g-c)$. For avoiding outer prices, at least $a-m+g$ independent rotating directions are killed on the even part. Thus the price tests reinforce each other.
