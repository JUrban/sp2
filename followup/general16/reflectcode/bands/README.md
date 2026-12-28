# Short vectors for an unrestricted metric

[Rank-five reduction](../twoextra/twoextra.pdf) · [Even metrics and examples](../primal/README.md)

Let a full Euclidean lattice $M$ in dimension sixteen carry a binary labeling $\pi:M\to V$. Write $C$ for a nonempty set of occupied labels with separation at least two in $\pi^{-1}C$ and $S$ for the labels of vectors of lengths strictly between zero and two. Thus $S\cap (C+C)=\emptyset$. Count lines, meaning antipodal pairs, and use ordinary squared lengths $d_x=|x|^2$. No integrality assumption on lengths is used.

## A length-dependent count

On $S$ join two distinct labels when their sum belongs to $S$. Use an independent set of labels in this graph. For distinct lines of these labels,
$$
 2|x\cdot y|\le d_x+d_y-4
$$
since $x+y$ and $x-y$ are nonzero and both labels lie outside $S$. The same argument works for two distinct lines of the same label. In particular at most one line in the independent set has square below two.

For any collection of these lines write $z_x=d_x/2-1$. For arbitrary nonnegative weights $w_x$ one has
$$
 \frac1{16}\left(\sum w_x(1+z_x)\right)^2
 \le \sum w_x^2(1+2z_x)
      +\frac12\left(\sum w_x\right)\left(\sum w_x z_x^2\right)
      +\frac12\left(\sum w_x z_x\right)^2.
$$
Apply the trace and rank inequality to the Gram matrix of $\sqrt{w_x/2}\,x$. The off-diagonal entries in absolute value are bounded by $\sqrt{w_xw_y}(z_x+z_y)/2$. Sum their squares and subtract the diagonal terms of this majorant.

A more convenient count results if all $d_x\le u$, with $2\le u<8/3$. The absolute inner products of unit directions on distinct lines are bounded by $p=1-2/u$. Indeed $(d_x+d_y-4)/(2\sqrt{d_xd_y})$ is increasing in either variable when both are below four. The same trace and rank inequality with unit directions gives
$$
 m\le \left\lfloor \frac{16(1-p^2)}{1-16p^2}\right\rfloor
$$
for the number of these lines. For all labels together multiply this bound by the fractional chromatic number of the graph, since an independent cover of weight $q$ counts every line at least once with cost at most $q$ times the bound. Round down again.

## Six sites

For the six-point affine basis the possible labels in $S$ are the four-sets and the full set in the even subsets of six indices. Represent a four-set by its complementary edge. Edges sharing a vertex are nonadjacent in the graph on labels, since the four-sets then add to a pair. The full set is isolated. Each of the six stars with the full set adjoined is independent, and taking each with weight $1/2$ covers $S$ at total cost three. Hence the following upper bounds hold.

| Squared length | Number of lines at most |
|---|---:|
| $d<2$ | 3 |
| $d<32/15$ | 48 |
| $d\le 11/5$ | 54 |
| $d\le 9/4$ | 57 |
| $d\le12/5$ | 84 |

For the first row the possible four-set labels form a matching and are distinct. A line with the full label precludes any other line below two. If there are three lines below two their labels sum to zero. If the three squared lengths also sum to less than four, the three must form a triangle up to signs, since the mean square of their signed sum is below four but every nonzero signed sum has label zero. Conversely any two lines below two force a vector of length below two with the third label of the matching by the parallelogram identity. That third line need not have square below two.

## A test using successive independent short vectors

Write $D=\operatorname{covol}(M)$. This test uses the [companion lattice bound](../../../solo16/single/README.md) for all Euclidean lattices in dimension sixteen. Choose any subspace $U\subset V$. Greedily take shortest linearly independent vectors of $M$ with labels in $U$, stopping when all remaining vectors shorter than two are in their real span. Let their squared lengths in order be $d_1,\ldots,d_r$. Then
$$
 D\ge16\,\frac{|U|}{|V|}\prod_{i=1}^r\frac{\sqrt{d_i}}2.
$$
Indeed, in an orthonormal basis adapted to the flag of successive spans, stretch direction $i$ by $2/\sqrt{d_i}$ for $1\le i\le r$. Leave the orthogonal complement unchanged. Every short vector whose first containing span has dimension $i$ had length at least $\sqrt{d_i}$ and lies in directions stretched by at least $2/\sqrt{d_i}$. The stretched preimage of $U$ is now a packing lattice. Use its covolume to obtain the displayed inequality. This is the successive-minima argument with the sharp lattice constant, applied separately to each label subspace.

For the six-point case $|V|=32$. If the volume per site is below sixteen then $D<3$. For each of the fifteen four-sets $f$, use as $U$ the eight even subsets of $f$. Its only possible short label is $f$. Thus **each** of the fifteen classes must have a list of independent short vectors with
$$
 \prod_i (d_i/4)<9/16.
$$
At most three of these classes can rely on a line of square below two. In particular, if some class has just one short direction and its shortest vector has length at least $3/2$, the claimed density bound already follows. This condition is stronger than requiring every four-set to occur. It does not by itself give a contradiction.
