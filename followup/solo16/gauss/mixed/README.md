# The first two determinants for even rootless lattices in rank sixteen

[Read the 11-page proof](gap.pdf) · [LaTeX source](gap.tex) · [Construction at determinant 512](construction.md)

The proposed theorem gives **256 and 512** as the first two Gram determinants of even integral lattices in dimension sixteen without roots. Barnes–Wall is the unique lattice at 256. At 512 the draft proves existence. This class requires all squared lengths even and minimum squared length at least four. The two densities for unit balls are $\pi^8/(8!\cdot16)$ and $\pi^8/(8!\cdot16\sqrt2)$. There is no density gap of this kind for arbitrary real lattices since one can dilate Barnes–Wall.

The main calculation uses Poisson summation with quadratic weights modulo two and three. The supports of the transformed weights permit summing over some extra dual cosets. Sections 4 through 6 of the paper reduce the remaining cases using the determinant and the geometry of roots in even extensions. The paper stands independently of the general lattice optimality proof.

## Checking the argument

Preserve the relative directory structure. Starting in this directory, the first two commands use only standard Python 3. The next two need SymPy and python-flint respectively. The final script checks the case split and optionally the printed table with pdftotext from Poppler. It uses the mathematical deductions from the paper as assumptions. It does not formalize them.

~~~sh
python -B ../../even_check.py
python -B table.py primary
python -B ../../even_cross.py
python -B table.py second
python -B sieve.py --pdf
~~~

Both calculations are part of this project. The mathematics and software are open to independent review. The [first output](check.log), [second output](crosscheck.log) and [case audit](sieve.log) accompany the source. The [manifest](table.py) compares every input against the parameters and each calculated bound against its threshold. The command below regenerates the data rows printed on page 6.

~~~sh
python -B table.py tex
~~~

The 33 JSON files here are all the Gauss data. The initial even test uses [even.json](../../even.json). For each Gauss file the key "Z" contains the lists in Section 7. Binary parameter "a" controls the estimate at zero. "chi" is the signed parameter $c$ of Table 1, which encodes both sign and ternary nullity. "split" and "start" are $p_*$ and $s_*$. The experimental field "both" is zero throughout. The primary method uses exact rational arithmetic, positive Bernstein coefficients on subintervals, and Taylor bounds. The second uses polynomial recurrence, Arb enclosures of complex roots and interval calculations with a different threshold for the continuous tails.

## Search and reproducibility

With NumPy, the following command checks that rounding all 33 stored floating proposals gives exactly the integer lists in the files. The proof does not depend on these floats.

~~~sh
python -B search.py
~~~

[The search](search.py) consolidates the separate numerical experiments. Install SciPy as well to look for new lists. For instance the following commands run a binary test with a 20-root limit. Replace cap20 with a name in Table 1 for another problem. The optional switch --margin varies the signed slack in the linear program. An OptimizeWarning from SciPy about forwarding small_matrix_value to HiGHS is expected.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B search.py --case cap20 --output proposal.json
python -B check.py proposal.json
python -B crosscheck.py proposal.json
~~~

A fresh search may give a different list or fail either numerical convergence or exact verification. Only proposals passing the checks at the required threshold should be used. The main simulation runs used degrees 47 through 81. Search refinements included more precise handling of small matrix entries after the exact checks rejected several solutions. The [earlier binary version](../README.md) records the first, weaker 404 bound.
