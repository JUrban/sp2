# The lattice sphere packing problem in dimension sixteen

[Standalone paper](lattice.pdf) · [LaTeX source](lattice.tex) · [First arithmetic check](check.py) · [Second arithmetic check](crosscheck.py)

The research draft gives a computer-assisted proof that the Barnes–Wall lattice is the unique densest packing lattice in 16 dimensions up to similarity. For unit balls its covolume is 16. The claimed lattice optimum is $\pi^8/(8!\,16)$. This remains a draft for independent mathematical review. The case of general packings is open.

The main idea is to sum inequalities across the three sides of triangles of lattice vectors. This gives bounds on vectors with lengths close to the shortest length and on the total error in their inner products modulo one. A shifted Poisson estimate converts that error into distances to the dual lattice. The nearest dual vectors of a generating set determine one symmetric even form. At a density optimum, perfection identifies this form with the original metric.

## What to read and run

The 19-page PDF contains the proof, a specification of the checks and all 844 integer coefficients. The accompanying code runs on those coefficients from the JSON files. Use this directory as the working directory. Keep the parent and sibling directories in place. The code does not use a solver, download data or modify the certificate files.

~~~sh
python -m pip install numpy python-flint sympy
sha256sum -c INPUTS.sha256
python -B check.py
python -B crosscheck.py
~~~

The first implementation needs NumPy and python-flint. The second additionally uses SymPy. The separate optional check below needs the command pdftotext from Poppler. It parses the typeset appendix and the source and compares the lists with the inputs used by the verifiers.

~~~sh
python -B tables.py
~~~

See [the first log](check.log), [the second log](crosscheck.log), [the appendix check](tables.log) and [input file hashes](INPUTS.sha256). The second implementation checks the same mathematical claims with different expansions, partitions and arithmetic. Both programs and the argument were developed in one research session. The tests do not account for a shared mathematical mistake, and this work has not been independently peer reviewed.

## Dependency map

| Role in the paper | First implementation | Second implementation |
|---|---|---|
| Matrix signs, Fourier inequalities, pairs and triangles | [weighted](../rounding/weighted.py), [radial and pair](../cyclic/tests16.py), [triangles](../cyclic/verify.py), [Bernstein helpers](../partner_check.py) | [weighted](../rounding/weighted_cross.py), [substitutions](../cyclic/cross.py), [power expansions](../partner_cross.py) |
| Projected moments, large characters, index estimates | [projection](../rounding/projection.py), [Poisson](../rounding/shift.py) | [rational check](../rounding/estimates_cross.py) |
| Even lattices and roots | [integer check](../even_check.py) | [Sturm check](../even_cross.py) |

This version uses three weighted records and four cases in Table 1. The energy record also gives $D>15.9$. The [earlier draft](../rounding/README.md) used an additional record for the cosine energy alone and a separate preliminary density bound. Its parameters differ. Use the two top-level scripts in this directory to check the paper. All computational inequalities and thresholds used by this version are specified in the PDF.

The [optional search scripts](../rounding/search/README.md) reproduce the three weighted data files and the shifted test. The additional record designated 9 in those scripts was used in the earlier draft. All three of the coupled searches for the paper and the shifted calculation reproduced the respective integer files byte for byte in the original environment.
