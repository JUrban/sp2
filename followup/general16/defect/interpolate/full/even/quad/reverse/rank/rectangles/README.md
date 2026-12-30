# A line graph condition on a contact sphere

Read [the proof](rectangles.pdf) or [the source](rectangles.tex).
Among the squared distances between touching neighbors of a
single center, allow even integers and 7. Join pairs at 7.
After discarding isolates, suppose the graph is obtained from
the line graph of a simple graph by replacing vertices by
independent sets. This holds in particular at binary adjacency
rank at most four. The mean degree over nonisolates is at most
146. The star has at most 4320 points. At equality it is integral,
antipodal and a spherical 7-design. The argument combines real
affine orthogonality with lower-dimensional angular inequalities.
The counting step uses both endpoints of each edge.

The band condition for applying this to densities is in
[the preceding paper](../lifts.pdf), Corollary 2. At larger
binary ranks the line graph condition is an additional assumption.

## Reproduction

In this directory with Python 3.10+ and the standard library, run

    set -eo pipefail
    python -ISB check.py | diff -u check.log -
    python -ISB audit.py | diff -u audit.log -

The first checks the exceptional seven-dimensional estimates, the
angular inequalities on 473 subintervals, and 17712 incidence tests.
The second constructs polynomials in a different basis, bisects each
argument interval again, and independently enumerates the dimension
profiles. They share the numerical data. The geometric reductions
and the exceptional-height argument are in the paper.

Optional numerical searches use NumPy and SciPy. In a separate
copy, with one BLAS thread per process, run

    python -B search.py && python -B incidence.py

These searches write the data files. Only the rational checks are
used to verify the inequalities.
