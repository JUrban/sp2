# Five short distances

[Six-page extension](short.pdf) · [TeX source](short.tex) · [Two-diameter paper](../annulus.pdf)

The local hypothesis at zero tolerance allows squared distances 4, 6, 8, 10, 12 and anything at least 14. There is also a positive, unspecified tolerance. The extension requires no lattice or periodicity hypothesis. This is a draft for review. Unrestricted optimality is open.

In this directory run one or both sequences.

~~~sh
python ../cross.py && python cross.py
python ../verify.py && python verify.py
~~~

The first sequence needs only Python. The second uses python-flint 0.9.0. Both use the appropriate coefficients.json from the directory of each script. They check the arithmetic used in the two papers, with no numerical search needed.

For the optional search, Python 3.12 with NumPy 2.5.5 and SciPy 1.18.1 reproduces the inputs. The last line of search.log is JSON. The solver uses floating point for discovery only.
## Correction, 27 December 2026

Use the revised drafts for both papers. The earlier reflection formula had the wrong sign on the projection in incoming terms. See the [correction note](../README.md). The revised polynomial checks still imply the factor 0.96. Run the optional coordinate tests from the parent directory.
