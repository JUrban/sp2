# Local shift errors with variable orientations

**Theorem.** There is an absolute $\delta>0$ with the following property. Take a packing of separation $\sqrt2$ formed by full layers $\{p\}\times(x_p+U_pD_7)$ in $\mathbb R^2\times\mathbb R^7$. The $U_p$ may vary. Fix a half-grid $G=\tfrac12\mathbb Z^7$ in orthonormal coordinates. Call a pair of sites relevant if the two sites and some third projected site lie in a common **open** disk of radius $R=1/\sqrt2$. Suppose on relevant pairs every difference of internal centers is within Euclidean distance $\delta$ of $G$. Then the upper number density is at most one, sharply.

It suffices to check $U_pD_7\subseteq G$ at the sites of relevant pairs and $\operatorname{dist}(x_p-x_q,G)\le\delta$ on those pairs. This is equivalent for small $\delta$. Indeed for any translation vector of one of these layers, all its multiples are within $2\delta$ of $G$ by subtraction. A nonzero residue in any coordinate modulo half-steps has a multiple of distance at least $1/8$ from zero. The [four-class example](../../../local/d7-four-shift-fibers.md) attains the bound. The tolerance is existential.

We combine the [four-label reduction](rotation.md), [pairing proof](tolerance.md) and [local shift argument](../../a53/binary/local.md). There are three points needing verification. The local charges must still be consistent, mixed triangles now have only a linear bound on their possible losses, and the companion argument must supply enough actual internal contacts in the two different frames.

## Local charges

For any two projected sites there is a separation of at least $1/2$. Against any point, round in the frame of the other layer, with largest coordinate error $m$. The internal square is at most $7m^2+1-2m\le7/4$ on $[0,1/2]$ after parity correction. Thus every fixed-radius disk has a uniform bound on the number of sites.

In the graph of relevant pairs, every ball of any fixed graph radius $L$ about a nonisolated site admits rounded layers in a common translated grid, with actual shifts differing from these by vectors of norm at most $L\delta$. Indeed propagate nearest differences along paths from the root as in [the local shift proof](../../a53/binary/local.md). For $(2L+1)\delta<1/2$ each edge difference agrees with its unique rounding, by separation of grid points. The relative data of each connected subpatch therefore agree in all charts containing it, up to common translation. Use $L=10$ throughout. A chart gives the [classes and distances](rotation.md) on every pair in it, even nonedges. The finitely many frames and shifts modulo their lattices, after subtracting the common origin, allow subsequences with fixed discrete data.

Use the assignment of the [angular audit](../../a53/binary/ledger.md), with all cuts including those of like-parity diagonals only on graph edges and negative triples tested only when all three edges are present. An isolated site keeps the baseline disk of radius $3/5$. All triple overlaps off boundaries give graph triangles. Every block passing the strict angular eligibility test also gives such a triangle, since a point on the radius-$3/5$ circle of the center site is then within $3/5$ of both competitors. At an interior mixed corner all three sites are in one open $R$-disk, as is any fourth competitor in its closed circumdisk. Thus the group and transfer decisions agree. Companions used in the multiplicity proof have actual edges to their supported sites. The entire tests are within the indicated charts.

All hypotheses of the [angular audit](../../a53/binary/ledger.md) are met with Hamming distance replaced by $K$. Rounded separation bounds in §4 of the rotation proof hold up to $O(\delta)$, by the triangle inequality for the perturbed internal shifts. Every use of binary labels in the strict estimates requires at most four classes as before. No graph edge is needed between unrelated participants when only their separation is used. For equal-class edges the unrotated estimates hold in the frame of the class. In particular for opposite parities the squared gap is at least one plus the sup norm of the relative shift error in that frame. This supplies all single-class corner tests, including the quadratic deficit estimate on a diagonal.

We obtain multiplicity at most two and, in the notation of (3) of that audit, nonnegative remainders $e_p=\beta e_p^0/2$ with
$$
 \sum_{p\in F}|A_p^{\rm ret}|\ge |F|+\sum_p e_p+\sum_{T\in\mathcal T} d_T,
 \qquad d_T=[T]-1/2.
 \tag{1}
$$
Here $F$ is any finite family, brackets denote planar area and $\mathcal T$ is the set of critical triangles. Relevance can always be computed in that finite family. Critical triangles have $d_T\ge -C\delta$ by the perturbed separation bounds and smoothness of area on the acute critical box. If $\delta\to0$ and $d_T^+\to0$, strict monotonicity on the limiting box forces the exact shape with squares $1,5/4,5/4$. Consequently the limiting square and mixed sectors in the audit hold at a site with $e_p\to0$ and all incident $d_T^+\to0$.

## Paired triangles in two frames

Use the planar diagram $A,B,C,E,F,G$ of [the six-site estimate](pair.md), writing the site name also for its rounded cube class when unambiguous. Replace its word conditions by
$$
 A=B,\quad E=A^*,\qquad F=G=C^*,\quad K(A,C)=3
$$
with opposite layer parities on each base $AB,FG$. The frames of $A$ and $C$ may differ. Use a common chart on the six sites. We prove that the same estimate $[ABC]+[EFG]\ge1+c_*\epsilon$ holds, where $\epsilon$ denotes maximum error after the planar normalization and subtraction of the first site's internal shift error, as in that proof.

Consider a sequence with errors tending to zero. Pass to fixed rounded classes and parities. The limiting internal distances must allow the exact planar configuration. In the frame of $A$, every point of the rounded layer $C$ has at least three quarters in squared distance to each of the two parities of $A$ and at least one in squared distance to the chosen layer of $E$. Hence its displacement from $A$ has only integers and halves, with three or seven half-odd entries. Indeed four odd quarters would require at least two halves by comparison to the closer base parity. Relative to $E$ the number of halves would then be at most one, giving squared distance at most $1/2$ if one remains, or at most $3/4$ if none remain. With no odd quarters, three halves are needed, and four through six would leave one through three halves at $E$, equally impossible. At least one choice has exactly three by $K(A,C)=3$ and the distance bound of the rotation proof. Fix such a point and denote those three coordinates by $J$.

Let $U,V$ be the frames of $A,C$. As in §3 of [the rotation proof](rotation.md), $W=U^\top V$ is half-integral since the full parity layer of $C$ only gave half-integral coordinates in frame $A$. The fraction patterns of $F$ relative to $A$ include the complement $J^c$. In fact $s_U-s_V$ is a sum of the two integer-frame lattice vectors by §2 there, so adding $s_U$ to the chosen point of $C$ gives a representative of its opposite cube class modulo the integer lattice of $A$. In that representative one can toggle the parity in the opposite cube class if necessary by $V\mathbf1$, since $W\mathbf1$ is integral. Thus there are such points in **both** $F,G$.

We may now repeat the velocity proof of [the paired area estimate](pair.md). Use those specific translated points and the rounding bound there in frame $A$ for $AC,BC,EF,EG$ on $J$, and $EC,AF$ on $J^c$. These are upper bounds for the true internal minima, exactly what is needed. Use the actual common frame on each separate row for its unit edge and both half-unit edges. The row estimates force the same vanishing of relative internal velocities within each row. The three coordinates in $J$ are fixed between rows by $AC$, and the other four by $AF$ after the vertical motion vanishes by the opposite signs on $AF,EC$. Hence there is no nonzero normalized velocity with nonpositive area derivative, as required.

## Forcing and summing the pairs

Match two critical triangles when they have the displayed six-site chart data and are sufficiently close to the joint configuration in both planar normalizations. In that configuration $A,B,C,E$ are in an open $R$-disk about $O=(0,3/8)$, and $C,E,F,G$ in one about $(0,5/8)$. Thus for sufficiently close configurations the chart data on the six sites are unambiguous. Choose the fixed neighborhood sufficiently small for the paired estimate, and then choose $\delta$ small. The match is unique since the three slots of the second triangle are prescribed up to interchanging its two base vertices, with site separation at least $1/2$.

For a matched pair divide $d_T+d_{T'}\ge0$ equally between the triangles. For each unmatched triangle retain $d_T^+$. Add these amounts in thirds to the three vertices of the respective triangles, obtaining enhanced remainders $g_p\ge e_p$. Let $\mathcal B$ be the unmatched triangles with negative $d_T$. Define
$$
 U_F=\bigcup_{p\in F} B(p,R),\qquad
 \mu=\sum_p g_p\delta_p+
 \left(2\mathbf1_{U_F}-\sum_p\mathbf1_{A_p^{\rm ret}}\right)dA .
$$
Here $\delta_p$ is unit point mass. This is a nonnegative measure. Equation (1) gives
$$
 2|U_F|-|F|\ge\mu(\mathbb R^2)-C\delta|\mathcal B|.
 \tag{2}
$$

There is a uniform $\eta>0$ for all sufficiently small $\delta$ such that $\mu(B(O_T,10))\ge\eta$ at the circumcenter $O_T$ of every $T\in\mathcal B$. Otherwise let $\delta\to0$ and this mass tend to zero. Normalize the offending triangle to have limit $ABC$ as displayed. Local separation permits passage to limits on bounded patches with all edge, sector and class data fixed, as in [§6 of the perturbation theorem](tolerance.md). The remainders tend to zero, forcing every incident critical triangle in the inner patch to approach the reference shape. Indeed $d_T^-$ is uniformly $O(\delta)$, so an incident positive part tending to a positive number cannot vanish on averaging. Thus the limiting sectors described after (1) hold throughout a neighborhood of $O=(0,3/8)$.

Near $O$ the three sites $A,B,C$ retain at most one copy of each point off boundaries by selection. There must be a fourth site $q$ with a limiting sector containing $O$. Indeed on each sufficiently small disk about $O$ the multiplicity deficit tends to zero, and the areas outside the sectors converging to the limiting pieces tend to zero. Use shrinking disks and pass to a subsequence fixing a fourth site and its sector. The three original vertices are strictly within $R$ of every point in these disks. The fourth covering site is also within $R$ off boundaries, so all four are joined in the actual graph. The neighbors defining its sector and adjacent sectors belong to the same chart. Thus no edge is inferred from a merely limiting equality at distance $R$.

Apply [the contact calculation at the circumcenter](../../a53/binary/contacts.md) to $q=(x,y)$. Its first inequalities use only $A,C,q$, their $K$ distances and $|O-q|\le R$, and show that $q$ has class $A^*$ with
$$
 -1/3<y\le0,\qquad |x|\le x^2+y^2\le (64/41)y^2.
$$
This cannot be a square sector. Two perpendicular unit directions from $q$ to sites of its class enclose $O-q$. The angle between $C-q$ and $O-q$ is below $45^\circ$ by $|x|\le64/369$ and $3/8-y\ge3/8$. Thus one of these two directions is within $45^\circ$ of $C-q$. Since $|C-q|<\sqrt2$, its unit neighbor is at distance below one from $C$, impossible because $K(A^*,C)=4$.

Hence the sector belongs to a limiting critical triangle containing $O$. Its vertices cannot be $A,B,C$ since they are at $K$ distance at least four from $q$ and this triangle uses distances zero and three. The rest of the [contact calculation](../../a53/binary/contacts.md) therefore forces that triangle to be exactly $EFG$ with the required classes. It uses at most four classes, namely those of $A,C,q$ and the other class in the second triangle. The six-site chart is consistent on their actual connected graph. Thus the triangles are matched for every sufficiently late member of the sequence, a contradiction.

Finally the disks in the mass estimate have bounded multiplicity $N$ by planar separation and bounded incidence. Consequently $\eta|\mathcal B|\le N\mu(\mathbb R^2)$ and (2) is nonnegative for sufficiently small $\delta$. The finite estimate yields the claimed density as in [the exact case](rotation.md). $\square$
