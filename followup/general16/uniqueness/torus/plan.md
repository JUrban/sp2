# A finite test for the Euclidean hierarchy

January 2, 03:21 UTC. The question in the reader's follow-up to memo 9 was whether four points can be sharp for the general Euclidean problem.

Use all 256 labels of the reciprocal grid modulo Barnes–Wall, **dilating both lattices** by $2/\sqrt3$. Take formal occupations in the finite graph of nonsingular differences. At most nine labels really fit but the Barnes–Wall target is $65536/6561$, just under ten. This is a different question from the undilated reciprocal-grid packing problem.

* Test only the mark-conditioned positivity of [Cohn, de Laat and Salmon, Definition 2.2](https://arxiv.org/abs/2206.15373). Try the formal size $n=16$ through triples, 12 through quintuples and 10 through sextuples. Give each affinely independent allowed tuple of a given size the same weight. Drop all dependent tuples. Compute the matrices on extensions of $j$ marks, $0\le j\le 4$, using the small Walsh matrices and their compressions. Then translate uniformly on the torus and test kernels on any compact region. Keep track of repeated labels.
* Challenge the result with **unmarked squares of arbitrary quadratic counts**. Fourier transform the pair labels under simultaneous translation. The two sectors indexed by zero and singular characters already suggest a bound below 9.57 even for fluctuating totals. Check the remaining nonsingular sector and try to solve the exact four-point problem on this graph.
* If the square condition does distinguish them, determine what the finite test really implies about the unrestricted Euclidean problem. Check whether a stronger witness can survive this last test by changing the presentation or losing orientation.

Numerical experiments have no force in this plan. A short proof by elementary linear algebra should suffice for at least the first two claims.
