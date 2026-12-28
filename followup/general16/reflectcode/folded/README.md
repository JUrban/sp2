# Short directions and odd binary relations

**[New stretch argument](../singleline/README.md)**. The sharp bound now holds above $793/2048$ occupancy at every binary rank. The last six-site case would require at least 27 short lines in the four-set classes to attain or improve on the target density.

[Eight-page draft](folded.pdf) · [LaTeX](folded.tex) · [Polynomial tests](check.py) · [Index-two extensions](extend.py)

Consider a dimension-sixteen lattice $M$ with a surjective binary labeling and an arbitrary set of occupied labels at separation two. Let $\alpha$ be the occupied fraction of the labels. Here are two sufficient conditions for the sharp upper density $\pi^8/(16\cdot8!)$ and even squared distances at equality, in any binary rank.

* $\alpha>26333/65536$.
* $\alpha>1/4$ and $M$ has ten antipodal pairs of squared length at most $2.001$.

These use the [companion lattice proof](../../../solo16/single/README.md) when every short label lies in a single affine hyperplane avoiding zero or there are no short labels. In the remaining case a shortest odd dependence gives a folded cube, bounding the occupied fraction by its positive and negative eigenvalue counts. The second hypothesis then gives volume per site **strictly above 16.02300824** without the lattice result.

## Independent of the lattice optimality proof

* **Theorem 2.** An ambient lattice with no three distinct points mutually closer than two, including collinear triples, has covolume above **6.4382000152** with ten lines of squared length at most 2.001 and above **6.0510647954** with the looser cutoff 2.003. A Gram eigenvalue condition also suffices. Section 6 applies the result to six independent translates. For example, 28 lines carrying four-set labels at the looser cutoff imply volume per site above 16.13617278. The general six-site case is still open.
* **Theorem 3.** For all 65,535 index-two extensions of Barnes–Wall we classify the periodic separated subsets occupying half the sites, allowing arbitrary periods. Of these extensions, 63,240 permit only the original lattice and its other coset, 2,160 also permit its reflection and a translate of that reflection, and 135 allow independent parity choices in 32 coordinate layers. Every equality pattern has even squared distances. Section 8 gives a quantitative local consequence for arbitrary subsets.

## Reproduction

The first three programs use only standard Python with assertions enabled.

~~~sh
python3 -ISB check.py
python3 -ISB audit.py
python3 -ISB extend.py
python3 -B recheck.py
~~~

[First sign log](check.log) uses 66 univariate Sturm tests for each set of integers in [case5.json](case5.json) and [case15.json](case15.json). [Second sign log](audit.log) uses the Laguerre recurrence and works directly with the vertex of a quadratic. [The direct extension check](extend.log) uses Euclidean division in the row lattice. [The other implementation](recheck.log) works in a different basis with Hermite normal forms and needs python-flint. Neither verification uses a solver.

The optional [search](search.py) uses SciPy and NumPy, writes trial5.json and trial15.json in the current directory and reproduced both stored arrays here. The proofs use the integers printed in Section 7.
