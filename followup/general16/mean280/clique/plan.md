# How can common neighborhoods constrain each other?

December 31, 07:33 UTC. An immediate gap from squared distance four to six still allows **320** common contacts along one edge. The [projected construction](../../link15/README.md) uses ten six-element supports with intersections of size two and all thirty-two even choices of signs on each. There are also 87 contacts in this set from each of its members. Fifteen come from the same support and eight from each other support. This rules out the proposed 280 and 75 at individual links under just this gap. It leaves the **mean** question open.

## A test on cliques of contacts

Start with a finite packing. Let $C_k$ count ordered cliques of $k$ points at all squared distances four. The points touching all $k$ form a spherical code in dimension $17-k$ at squared radius $2(k+1)/k$ about the centroid. Sum over the cliques.

* $D_k(a)$ counts ordered pairs of distinct common neighbors at squared distance $a$.
* $E_k(a,b,c)$ counts ordered triples of distinct common neighbors with corresponding squared distances.
* $D_k(4)=C_{k+2}$, $E_k(a,4,4)=D_{k+1}(a)$. No factors appear in these identities.
* Impose the two- and three-point harmonic tests at each link, using the points of the link as the varying points in the code. Border the zeroth moments with a constant row, hence with the number $C_k$ of cliques for the first test or $C_{k+1}$ of extended cliques for the second.
* If $a>4$, the numbers $D_k(a)$ are also sums of counts of ordered $k$-cliques in links of a pair of sites at squared distance $a$. They start at another radius. Do these further constraints help?

A hierarchy at a single center would instead keep the first vertex fixed and run the same counts with rooted cliques. The test can start with one 16-dimensional contact sphere whose only distances are four and values in $[6,16]$ in squared length. The target there is either $C_2\le4320 C_1$, or $C_3\le280 C_2$. With all distances allowed beyond four we seek information about weighted versions of these statements. The [density transfer](../../response/README.md) needs the second count for the whole packing, including mixed radial labels, to approach the sharp bound.
