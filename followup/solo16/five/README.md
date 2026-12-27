# Barnes–Wall optimality with a gap

[13-page proof](five.pdf) · [LaTeX](five.tex) · [Generating-set lemma](generation.md) · [Optional search](search/README.md)

For a 16-dimensional lattice with minimum squared length four, if every longer vector has squared length at least five then its covolume is at least sixteen. Equality characterizes the Barnes–Wall lattice. The proof gives an existential extension to squared lengths in $[4,4+\epsilon]\cup[5-\epsilon,\infty)$. Unrestricted lattice density and general sphere-packing density remain open.

The proof is self-contained with the four coefficient files. They are [joint.json](joint.json) for the two coupled tests, [generate.json](generate.json) for the generating set, [lattice16.json](../kissing/lattice16.json) for the auxiliary strict kissing bound, and [even.json](../even.json) for the last classification step. The [companion kissing paper](../kissing/kiss.pdf) proves the stronger equality statement for kissing numbers.

## Replay

From the directory containing this file, run

~~~sh
python -B replay.py
~~~

This runs all nine verification scripts and stops on any error. The first suite needs Python 3, python-flint and a C++20 compiler called c++. The second suite uses SymPy, NumPy and python-flint and can run without a compiler. To choose only one, add the argument primary or second. Tests used python-flint 0.9.0. No floating-point solver or external downloads are needed for verification in an environment with these dependencies installed. The two suites use different representations for the kernels, regions, radial functions and sign tests. Both use the same mathematical reduction, which is given in the paper. These are computer-assisted proofs and are open for review.

The optimizer and rounded data are documented in the search subdirectory. To build the PDF, run pdflatex on five.tex at least twice.
