# Lattice kissing in dimension 16

Working result. The upper bound is 4320 shortest vectors in any lattice in 16-dimensional Euclidean space, without a gap hypothesis. Barnes–Wall attains it. This concerns the maximum kissing number among lattices. It does not imply a bound of 4320 for arbitrary spherical codes or resolve lattice packing density.

[Counting argument](../contact-triples.md). The certificate here uses half the raw inner product in that note, with a separate tag for contacts. The primary exact check is in check.py with simplex.cc. Run the following in this directory with Python-FLINT and a C++20 compiler.

~~~sh
python -B check.py
~~~

The independent implementation reconstructs the inequalities with SymPy and uses tensor products on five cube charts. It tests positive definiteness by rational elimination. The verifier uses Python integers for the initial coefficients and fixed-width integer lower bounds for the subdivisions.

~~~sh
python -B cross.py
~~~

Both tests pass on Python 3.12.3 with python-flint 0.9.0, SymPy 1.14.0, NumPy 2.5.5 and GCC 13.3. See check.log and cross.log for the outputs. The two programs only share the integer input lattice16.json.
