# December 31, 12:46 UTC · The missing antipodes

Assume full binary rank in [the occupancy problem](../../defect/interpolate/full/even/quad/reverse/occupancy/README.md). Thus the difference lattice $M$ after scaling by $\sqrt2$ is even with odd determinant. Only determinant one needs new work. The label graph has vertex set the occupied classes modulo $2M$. Give label $i$ the fraction $f_i$ of its available sites occupied in a common limit. Target $\sum f_i\le16$. Let $k_i$ be the rank of the differences to odd neighbors. The earlier argument gives $f_i\le2^{-k_i}$ by fixing one binary bit on every shift to an occupied point in the same class for each independent odd difference.

## Charge for rejections

Greedily take an independent set in order of increasing $k_i$ and put $F$ equal to its mass. Reject to the first accepted neighbor. There are at most nine nonempty rejection groups. On the span of the accepted classes the rows of the binary adjacency matrix are affine, and the columns for one rejected member per group give independent affine functions, by triangularity.

For a group at row $i$ put $m$ equal to the least $k_j$ rejected to that row. Define
$$x=2^{m-1-k_i}\in\{1/2,1,2,\ldots\}.$$
Except for the first row the whole group has mass at most $1/(4x)$ since the differences to those vertices have fixed nontrivial pairing with the step to the first row. Even the first row contributes at most $3/(8x)$ by a binary quadratic form count. Conversely the representative with rank $m$ can be adjacent to accepted mass at most $x$. Its adjacent accepted labels form a subset of an affine space of dimension at most $m-1$ and none was accepted before row $i$. Avoiding $s$ representatives restricts accepted labels to affine dimension at most $8-s$. The witness argument in the earlier paper gives
$$F\le (3/2)^{8-s}+\sum_{a=1}^s x_a.$$
Only the two and three smallest $x_a$ are needed. Combining the inequalities, $F\le44/3$ would imply total mass at most $191/12$.

## Price for all accepted labels

Their preimage sits in an even unimodular lattice $H$ by completing a totally singular space over the binary field. Fix any accepted site $a$ and any root $r$ in $H$. At $a+r$ a full star of 32 occupied root neighbors needs the antipode $a+2r$. That is impossible whenever $r$ pairs oddly with a difference to an odd neighbor (using twice the product). In every star the number of unpaired occupied root neighbors is at most three times the shortfall from 32, by orthogonality of components. Thus for $h_i$ forced absences at class $i$,
$$ 1536(16-F)\ge\sum f_i h_i.$$
The incidence word of $i$ against an independent witness list has weight $b$ and forces $b$ independent characters on $H$. The E8 product gives $h_i\ge224(1-2^{-b})$. In the checkerboard model allow a one-dimensional kernel on roots and get $h_i\ge384(1-2^{1-b})$. The incidence words are distinct. Their first three weight caps are 1,4,7. This should give the required estimate on $F$. Check all shifts and constants, especially the order of the greedy grouping and scaling of the root counts.
