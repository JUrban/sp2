# Rounding an orthogonal projection to a matching

Let $Q$ be any orthogonal projection of rank $p$ in $\mathbb R^m$. Set
$f_{ij}=(4Q_{ij}-1)_+$ on unordered pairs of distinct indices. Then **$f$ is a convex combination of matchings of size at most $p$**.

## Vertex and odd set inequalities

Write $q=Q_{ii}$ and $x=Q_{ij}$. We have $\sum_{j\ne i}Q_{ij}^2=q(1-q)\le1/4$. Thus $x\le1/2$ and $f_{ij}\le 4x^2$. The incident sum of the $f$'s is at most one. For a row with $k$ positive incident entries (possibly inside a restricted set of indices) its sum is at most
$$
 4\sqrt{kq(1-q)}-k\le2\sqrt{k}-k.
$$

On an odd set of $s$ vertices the sum on internal edges is at most $(s-1)/2$. For a singleton this is clear. If a vertex has at most one positive neighbor inside the set, remove the vertex and that neighbor (an arbitrary other vertex if none). The loss is at most one, so apply induction. Otherwise every incident sum within the set is at most $2\sqrt2-2<5/6$. This suffices at $s\ge7$. At $s=5$ it suffices if any degree is three or more, by using $2\sqrt3-3$ there. The cases left are a triangle or a five-cycle. For their adjacency matrix $A$, extended by zeros, the sum in question equals $2\operatorname{tr}(QA)-s$. The trace is at most the sum of the positive eigenvalues, respectively $2$ and $1+\sqrt5$, which suffices.

## Total mass

The sum over all edges is at most $\operatorname{tr}Q$. To see this, treat the support as a graph. For an isolated edge $ij$, $f_{ij}\le2Q_{ij}\le Q_{ii}+Q_{jj}$. For a vertex of degree $k\ge2$ its incident sum is at most $2q$, since $(k+2q)^2\ge16kq(1-q)$ by the quadratic discriminant. Charge each edge between two such vertices equally to the two endpoints. For an edge to a leaf $j$, pay up to $Q_{jj}$ from the leaf, charging the rest to $i$. If $q\le1/2$ this charges at most half the edge to $i$ because
$$
 Q_{jj}\ge x^2/q\ge f_{ij}/(4q).
$$
If $q>1/2$, the total charged to $i$ is at most $1-1/(4q)\le q$ by the vertex bound of one. This proves the total mass assertion.

## Convex hull

The vertex and odd set inequalities imply membership in the matching polytope by [Edmonds' theorem](https://www.epfl.ch/labs/disopt/wp-content/uploads/2018/09/matching_polytope.pdf). Intersecting with the total mass bound $p$ preserves integrality. Indeed, any new vertex has to cut an edge of the old polytope. Adjacent matchings differ in size by at most one. Otherwise their symmetric difference has at least two alternating paths, and swapping just one component gives another pair of matchings with the same midpoint. A segment that is an edge cannot have this property. Thus no new vertex can occur for integer $p$.

Consequently any nonnegative edge weights $B_{ij}$ have a matching of size at most $p$ that omits weight at most $2\sum_{i<j}B_{ij}(1-2Q_{ij})$. For $m\ge2p$ one can fill out the matching to exactly $p$ pairs. The factor two cannot decrease in general. For the projection onto the ones in three coordinates and uniform triangle weights, a matching omits two of three edges.
