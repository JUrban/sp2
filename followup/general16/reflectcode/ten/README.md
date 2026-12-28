# Ten short directions

[Four-page proof](ten.pdf) · [LaTeX](ten.tex) · [Integer coefficients](ten.json) · [First verifier](check.py) · [Second verifier](cross.py) · [Thirteen exact directions](../layers/README.md)

**Theorem.** A full lattice in dimension sixteen without three distinct points mutually closer than two has covolume strictly above **6.0281670014** when it contains ten antipodal pairs of squared length at most **2.0008**. More generally, ten vectors with Gram matrix of largest eigenvalue at most 2.008 suffice if they are independent. The proof uses a trigonometric inequality in ten coordinates and a Fourier test on the six-dimensional projection. It uses no earlier lattice bound.

**Six sites.** If the code is an affine basis in binary rank five, 28 such four-set lines or 35 such lines of any type imply volume per site above **16.0751120038**. A counterexample must have at most nine of the specified lines in each of the six five-site slices. These are necessary restrictions. The six-site problem is still open.

## Verification

Run the following checks separately in this directory with only standard Python. Compare [check.log](check.log) and [cross.log](cross.log). Each program reads the same integer arrays as the printed table.

~~~sh
python -ISB check.py
python -ISB cross.py
~~~

The first uses Sturm sequences. The second uses a three-term recurrence and interval subdivision. In both programs all proof computations are rational.

## Discovery

The optional [search](search.py) uses SciPy, NumPy and python-flint. It imposes sufficient linear conditions from the transformed polynomial coefficients on fixed intervals. The original run produces [search.log](search.log). The solver can vary across installations. It is not needed for the proof.

~~~sh
python -B search.py
cmp candidate.json ten.json
~~~
