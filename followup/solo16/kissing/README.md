# Lattice kissing in dimension 16

Working result. The upper bound is 4320 shortest vectors in any lattice in 16-dimensional Euclidean space, without a gap hypothesis. Barnes–Wall attains it. This concerns the maximum kissing number among lattices. It does not imply a bound of 4320 for arbitrary spherical codes or resolve lattice packing density.

[Counting argument](../contact-triples.md). The certificate here uses half the raw inner product in that note, with a separate tag for contacts. The primary exact check is in check.py with simplex.cc. Run the following in this directory with Python-FLINT and a C++20 compiler.

~~~sh
python -B check.py
~~~

A full proof and independent check are in preparation.
