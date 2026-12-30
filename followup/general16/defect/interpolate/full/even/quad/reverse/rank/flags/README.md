# Long pairs and two odd squared chord lengths

[Five-page paper](flags.pdf) · [LaTeX](flags.tex) · [Initial plan](plan.md)

The graph of odd squared chords in a contact sphere can use both
7 and 11. All other squared chords must be even. Assume the
adjacency matrix has rank at most four over the binary field.
Either test in Theorem 1 gives **4320 contacts** at most, with
integral products and an antipodal spherical 7-design at equality.

* The parity of the number of odd pairs in a subset is zero
  whenever each point has an even number of odd neighbors in it.
  The proof reduces to nine or five labels and does not use a
  computer.
* Or use the matchings in Section 1. This covers the case when
  all points with only integral products occur in opposite pairs,
  and allows some transitions between different matchings
  through unpaired points as well.

Theorem 3 uses real squared chords in $(6,8)$ and $[10.1,12)$ in
place of 7 and 11. It has a different test on the squared chords
of length 14. See Section 4 for the sharp density application
under the [switching condition](../lifts.pdf).

## Checks

From this directory with Python 3.10+ and the standard library,
and optionally SymPy for the second check, run

    set -eo pipefail
    python -ISB check.py | diff -u check.log -
    python -B audit.py | diff -u audit.log -

The first script builds two integer matrices on 60 marks and two
on 45 marks. It checks positivity by elimination, evaluates the
two extra products and checks signs on two full real intervals.
The second constructs the matrices independently with symplectic
coordinates and checks characteristic polynomials, zonal
expansions and root counts. The geometric arguments are in the
paper. Neither check requires a numerical optimizer.
