# The deep holes in 15D and a forced four-level repeat in 16D

Use minimum separation $\sqrt2$. Take any union $L$ of 16 disjoint isometric copies of $D_{15}$ that is a packing. This is the [maximum number of copies](../../geometry/unions.md). Write
$$
 L=\bigcup_{i=1}^{16}(b_i+U_iD_{15}),\qquad
 G_i=b_i+U_i\mathbb Z^{15},\qquad
 C_i=b_i+U_i(h+\mathbb Z^{15}),
$$
where $h$ is the vector of fifteen halves and the frames $U_i$ may differ.

**Theorem.** The covering radius of $L$ is exactly $\sqrt{7/4}$, and its deep holes form the disjoint union of the 16 cubic grids $C_i$. The decomposition of $L$ into the 16 checkerboards is intrinsic. A neighboring maximal layer at height $1/2$ above $L$ has exactly $2^{16}$ possible site sets, counting them in the fixed ambient coordinates. Every such choice extends uniquely to a bi-infinite packing of maximal layers at all heights $k/2$. Every one of these stacks repeats after four levels, with pure vertical period two. Each stack is a union of 16 isometric copies of $D_{16}^+$ sharing a coordinate axis.

These are equality statements for [the sharp 16D layer bound](layers.md). The uniform spacing is automatic at equality if the height set is periodic. For arbitrary upper densities, large or exceptional gaps need not disappear. The theorem concerns the stacks with every height $k/2$ occupied.

## The deep holes

For any target $y$ use the notation and identities from the [covering proof](covering.md). In coordinates of frame $i$ with origin $b_i$, write $c_{it}=\cos(2\pi x_t)$, $z_i=\sum_t c_{it}$ and $T_i=15-\sum_t c_{it}^2$. Then
$$
 \sum_i z_i=0,\qquad \sum_i(z_i^2+14z_i-15+T_i)=0. \tag{1}
$$
If the squared distance to $L$ is at least $7/4$, the same argument giving inequality (3) of the covering proof, with weak inequalities, gives $z_i+T_i/15\le1$ in every frame. For $z_i\ge0$, its second summand in (1) is at most $z_i^2-z_i\le0$, and for $z_i<0$ it is at most $14z_i(z_i+15)/15\le0$. Thus every term is zero. At $z_i=0$ this would require $T_i=15$, all coordinates odd quarters and squared distance at most $15/16+1/2<7/4$. The remaining possibilities are $z_i=1$ and $z_i=-15$, both with $T_i=0$. By the first sum exactly one frame has $z_i=-15$. This puts $y$ in its $C_i$.

Conversely, we show that **every** $G_i$ and $C_i$ lies in every constituent's half-grid. The equality result of the union theorem gives this containment for the checkerboards themselves. Hence for $U=U_j^TU_i$ one has $2UD_{15}\subset\mathbb Z^{15}$. Each row of $2U$ belongs to $D_{15}^*$ and has squared norm four. The all-half-odd possibility is ruled out because the sum of fifteen odd squares divided by four is not an integer. Thus rows of $U$ are either signed coordinate vectors or have exactly four entries $\pm1/2$ and zeros elsewhere. In either case both $U\mathbb Z^{15}$ and $Uh$ lie in the half-grid, proving the assertion.

On any $G_i$ or $C_i$ all $T_j$ vanish. Equations (1) give $\sum_j z_j^2=240$. On $C_i$ one has $z_i=-15$. The other fifteen $z_j$ have sum 15 and sum of squares 15, so all are one. This means seven half-odd coordinates in each other frame, giving squared distance exactly $7/4$ to each other checkerboard, and fifteen in its own frame. Thus $C_i$ consists entirely of deep holes. Similarly on $G_i$ one has $z_i=15$ and all other $z_j=-1$.

It follows that distinct $G_i$ are separated by at least $\sqrt2$, and the same is true of distinct $C_i$. Indeed a point of $G_i$ has eight half-odd coordinates in frame $j\ne i$, and a point of $C_i$ has eight integral coordinates in frame $j\ne i$. Consequently the $C_i$ are exactly the connected components of the deep-hole graph joining points at distance one. Each $G_i$ is intrinsic too, namely the grid of centers of the unit cubes of $C_i$. Intersecting with $L$ recovers the constituent $b_i+U_iD_{15}$ uniquely.

## Choosing a neighbor

Any maximal layer $L'$ at height $1/2$ must lie over deep holes, so $L'\subseteq\bigcup C_i$ in the common horizontal space. There is a common period lattice for $L'$ and all these grids. Indeed in a fixed constituent frame of $L$, every site of $L'$ lies in its half-grid by the preceding characterization. The row argument for $U$ thus applies to every constituent of $L'$ as well. For any of these frames $U^T(4\mathbb Z^{15})\subset D_{15}$ in the fixed coordinates. One can use periods $4\mathbb Z^{15}$ throughout.

On the quotient by these periods each $C_i$ is a connected regular graph of degree 30 for unit edges. The periods have length at least four, so neighbors remain distinct. The image of $L'\cap C_i$ is an independent set there, hence has at most half the vertices by degree counting. Equality is necessary in every component since $L'$ has density eight and each grid has density one. At equality every edge goes between the independent set and its complement. Connectedness forces one of the two parity classes. The two classes in each grid are available independently because distinct grids are separated by at least $\sqrt2$. This gives exactly $2^{16}$ choices and all are maximal layers.

## The recurrence

Choose $s_i\in h+\mathbb Z^{15}$ representing the selected parity on $C_i$. The layer at height $k/2$ is forced to be
$$
 L_k=\bigcup_i(b_i+U_i(ks_i+D_{15})). \tag{2}
$$
In fact, from any maximal layer the two neighbors at opposite half-steps must be disjoint as projected sets, because their vertical distance is one. They must therefore take complementary parities in all its grids. Given either neighbor, the other choice is forced and feasible, since the two opposite parities have mutual distance at least one within a grid and distinct grids are separated by at least $\sqrt2$. Applying this at each step proves existence and uniqueness in both directions. Formula (2) follows by induction because $2s_i$ has fifteen odd entries, so shifts by $s_i$ and $-s_i$ select opposite parities. Only one- and two-step comparisons are needed.

Now $4s_i\in D_{15}$ and $2s_i\notin D_{15}$, giving a four-level repeat. Each constituent over the even levels forms a copy of $D_{16}$, since its horizontal integer sum has the parity of the integral height. Odd levels give the translate by $(1/2,s_i)$ in its internal coordinates. This is $D_{16}^+=D_{16}\cup((1/2,\ldots,1/2)+D_{16})$ up to reflecting a coordinate when necessary. These 16 independently framed copies form the claimed packing.
