# The lattice kissing number in dimension sixteen

[Research draft](kiss.pdf) · [LaTeX source](kiss.tex) · [Integer certificate](equality.json)

Theorem. A lattice in 16-dimensional Euclidean space has at most 4,320 shortest nonzero vectors. Equality forces the Barnes–Wall lattice up to scale and isometry. There is no length gap assumption. This is a computer-assisted proof draft for independent review. The maximum packing density among lattices and the maximum kissing number among arbitrary configurations are separate questions.

The draft contains the full certificate as 103 integers. Its only computer-assisted lemma is Lemma 4 (the finite certificate, identified by name in the PDF). The proof sums a projected spherical harmonic kernel over shortest lines. Its sign is controlled by sharing each triple among its contact edges, then regrouping the shares around completed triangles. At equality the inequalities force integral inner products and a 7-design. A count modulo twice the lattice gives an orthogonal frame and determines the binary code. No library of lattices, optimization output or external data is needed.

## Reproduce the sharp result

Run the following from this directory. The programs accept the path of a replacement JSON file as an optional argument.

~~~sh
python -B sharp.py
python -B sharp_cross.py
~~~

* The first uses check.py and simplex.cc with Python-FLINT and a C++20 compiler. It proves positivity away from explicit zeros on five simplices, and uses a Taylor bound at each zero. The only floating-point choice is an edge for subdivision.
* The second uses cross.py with SymPy and NumPy. It reconstructs the projected kernels in actual cosines, uses direct signed shares, verifies the Hessian near the zeros, and subdivides unsorted boxes clipped by coordinate sums. There is no dependency on the first implementation. Both implementations were written in the same research session.
* Both give the exceptional triangle value 552129151587. Compare sharp.log and sharp_cross.log. The SHA-256 digest of equality.json is 5c722f36e2aa661b18e2a09ede074c90a0a24c40051068b2c894783016002b4c.

## A shorter alternative for the upper bound alone

The strict certificate lattice16.json uses N = 2161 lines. The same proof applies with 2161 in place of N, keeping the basis vectors fixed. Every nonexceptional condition is now strict, even at the former zeros, so local Taylor checks can be dropped. A set of at least 2161 lines contains nonexceptional triples, contradicting the sampling inequality. The checks are

~~~sh
python -B check.py
python -B cross.py
~~~

Outputs are in check.log and cross.log. These checks do not prove the equality characterization. The early [counting note](../contact-triples.md) used the raw inner product. The final paper and primary checker use half the raw inner product.

## Environment

The logged runs use Python 3.12.3, python-flint 0.9.0, SymPy 1.14.0, NumPy 2.5.5 and GCC 13.3. Only the packages of the chosen verifier are required. The optional [discovery code](search/README.md) has additional dependencies.
