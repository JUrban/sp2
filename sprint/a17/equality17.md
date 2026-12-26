# Many inequivalent sharp stacks in dimensions 17 and 18

Use $B_{16}$ layers consisting of 32 independently placed $D_{16}$ copies as in the [layer theorem](layers.md), always at separation $\sqrt2$. Two layers at the least possible projected distance $1/\sqrt2$ have only finitely many relative placements up to the first layer's periods, when the first layer is fixed. Nevertheless in dimensions 17 and 18 there exist continuum many noncongruent, nonperiodic packings attaining the respective sharp upper bounds for this class. Here nonperiodic means having no full-rank lattice of periods.

## Discrete choices at a neighboring position

For a target $y$ at squared distance at least $3/2$ from a maximal checkerboard union, the [covering proof](covering.md) gives, in the coordinates of each constituent, the following alternatives.

* The coordinates are all half-integral with six or ten half-odd entries.
* They are all odd quarters. In this case their nearest integral vector has odd sum.

To prove this, use the opposite pairs and write $c_i,z_i,T_i$ as in that proof. Estimate (5) there remains true with weak inequalities, by the same proof with $m\ge1/4$. Thus $z_i\le\|c_i\|^2/4$, and passing to the opposite gives $|z_i|\le\|c_i\|^2/4\le\|c_i\|$. By the second vanishing sum in (1), every frame must have $z_i^2=\|c_i\|^2$. Therefore $\|c_i\|$ is zero or four. In the first case each coordinate is an odd quarter and an even-sum nearest integer vector would give squared distance one. In the second, $z_i=\pm4$ with all cosines equal to $\pm1$, as claimed. Conversely either coordinate test gives squared distance at least $3/2$ to that constituent.

Thus all sites of any neighboring layer are in a fixed quarter-grid in the first frame. The first layer has a full-rank lattice of periods in this grid. Indeed each constituent frame has matrix $U$ relative to the first with $2UD_{16}\subset\mathbb Z^{16}$ by [half-grid containment](unions16.md). Thus $4U$ is integral by testing $2e_i$ and $8\mathbb Z^{16}\subset UD_{16}$. For a constituent of a neighbor, similarly $8U$ is integral, so $16\mathbb Z^{16}$ works for all layers at this one adjacent step. In particular there are finitely many possible neighboring site sets, since they are determined inside a bounded period cell on the quarter-grid.

## Independent choices at every projected point

Index coordinates by $(x,y)\in\mathbb F_2^2\times\mathbb F_2^2$. Let $C$ be the 32 binary words of affine functions evaluated on these points. For a matrix $M$ put $b_M(x,y)=x^TMy$. Use the four matrices
$$
 0,\qquad I,\qquad P=\begin{pmatrix}0&1\\1&1\end{pmatrix},\qquad I+P.
$$
Every difference of distinct listed matrices is invertible. Hence two words in different sets $C+b_M$ have Hamming distance 6 or 10. Indeed the sign sum of their difference has absolute value four, since summing first over $x$ gives zero except for one $y$, where the sum has absolute value four. Within a set the distances are 8 or 16 for distinct words.

In the line case take base $\mathbb Z/\sqrt2$ (geometric scaling), colored by two distinct matrices alternating by parity. In the planar case take $A_2/2$ and assign a different matrix to each of the four parity classes in a lattice basis. At a base point colored by $M$, for each word $w\in C+b_M$ choose **independently** one of
$$
 w/2+D_{16},\qquad w/2+e_1+D_{16}.
$$
Every same-position pair is sufficiently separated. Distinct colors give squared internal separation at least $6/4$, sufficient for any two base points. Equal colors at distinct points have projected distance at least $\sqrt2$. This proves all separations. There are exactly $2^{32}$ site-set choices at each point even after fixing the colors. The base and layer counts attain the corresponding bounds in [the table](layers.md). These examples are also decomposable into $D_{16}^+$ translates if the choices are coupled in complementary pairs, leaving $2^{16}$ independent choices per base point.

All resulting site sets lie in a fixed countable grid and span the ambient affine space. An isometry of a single one of them into this grid is determined by the images of one affine basis, so a congruence class accounts for at most countably many of these sets. Periodic ones form at most a countable subfamily, because period vectors lie in the countable difference grid and a bounded period cell has only finitely many sites. Thus continuum many congruence classes remain even after removing all full-rank periodic examples.
