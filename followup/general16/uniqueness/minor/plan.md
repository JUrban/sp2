# A smaller test of common contacts

December 28, 2026, 22:56–23:04 UTC.

Look at the seven-radius distribution in [the three-point draft](../cyclic/triples.pdf). Among two sites at distance 2.52, the expected common contact count is about 66.26. At distance 2.56 the proposed count is 57.80. But now the common contact sphere has diameter strictly below 3.12. This reduces all mutual distances to just five values, with one dominant contact distance.

* A scalar angular calculation on the residual 15-dimensional sphere gives upper bounds about 104 and 87. In a numerical test the same persisted for the spherical three-point inequalities. Neither answers the question.
* The Gram matrices have a special feature. Besides a constant matrix they are linear in the squared distances, which have a common denominator of 625. First I tried integer adjacency matrices. Near multiplicity of a noninteger eigenvalue limits their spectra via the determinant. The initial inequalities allowed both desired counts.
* A more direct determinant test works. Multiply an integral matrix of rank at most 16 by a scalar modulo an integer so that the residues are tiny off the diagonal, with diagonal in a suitable range. A large minor of the resulting matrix must be simultaneously small in absolute value and highly divisible. The choice of 22 modulo 399 works for both common contact questions.
* Next, test how the idea survives with real distances, using approximation of the spectrum in the opposite direction. A nontrivial range of allowed lengths could matter for general inequalities. The exact seven radii belong to a particular witness and are not assumed for the general problem.
