# How much does saturating a single incidence count force?

December 30, 03:21 UTC. Use mixed binary labels of length $n$ and three real coordinates, with squared distance $|v-w|_{\rm H}+|x-y|^2$. The [earlier count](../tetra.pdf) involved five kinds of neighbors. Try using **only pairs and triples**. At a fixed pair $ij$, at most six such contacts use $ij$. They form an octahedron of directions if six are present. Hence $B+3T\le6\binom n2$ at each site. A Fourier search charging deficits just in this count looks more promising than insisting on the full weight inequality. My first numerical try incorrectly omitted a normalization in the contact price, now fixed in the experimental code. No conclusion yet for density.

## Two steps

Suppose the six-direction bound is saturated at every pair at every site. For a triple $ijk$ at $p$ with unit vertical direction $e$ and other endpoint $q$, look at the pair $jk$ at $q$. Four directions in its octahedron are perpendicular to the edge back to $p$. Their endpoints give four distinct singleton or pair contacts at $p$ through $i$ whose vertical vectors have product one with $e$. This uses the squared distance additively in the horizontal and vertical parts.

Thus at $p$ fix $i$ with $c$ singleton and $b$ pair contacts. At $ij$ with $a$ of those pair contacts, the $6-a$ triple directions need $4(6-a)$ witnesses. Any external pair through $i$ gives at most two such products one by its norm, and any singleton at most three. No pair in the same octahedron contributes. Hence
$$
          4(6-a)\le 2(b-a)+3c .
$$
If both $b,c$ are positive, any singleton has component of magnitude one opposite each of the $b$ pair directions by using the corresponding saturated pair. The sign follows from the singleton-pair separation. Hence $c\le4$ and $b\le4$ by projecting the pair directions onto a circle. For $n\ge5$ choose $a\le1$ and get a contradiction. Thus an index with singletons gives all eight corners and no pairs.

Without singletons $b$ is even by adding $6-a$ over $j$, and $b\le12$ by a degree five spherical polynomial. Take the smallest $a\le3$. With $a=1,2$ there are too few ways for an external pair direction to give two products one. With $a=3$ equality in the resulting count forces three orthogonal pair directions and all three negative diagonals in that frame. These leave room for only three more directions witnessing even one product. Thus $a=0$. All twelve cuboctahedral positions are forced by $4\cdot6$ products. A nonempty pair group through this index then consists of four pair and two triple directions, and all triple directions are axial.

## Completion

The ordinary indices have degree three in their graph of pair groups. There is at most one singleton index since any two such indices see the same cube through their common pair. For odd $n$ there is exactly one. All frames agree locally by the common six directions, then along a triple edge by two-step witnesses and along a pair edge by the shared square. Repeats and singleton steps should all occur in the same component. Reducing the integral coordinates modulo two now gives a distance-four code. Every triple involving a free coordinate extends to a block. This propagates coverage of words of opposite parity by the generators flipping one free bit and any other bit. The resulting extended perfect code fills the component, whose covering radius rules out any other component. Then quantify what fails when there are defects.
