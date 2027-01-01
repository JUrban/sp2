# Packing by rows without periods

[Seven-page proof](rows16.pdf) · [LaTeX](rows16.tex) · [Weighted estimate](../roots/README.md) · [Initial question and experiments](plan.md)

For a packing in eight plus eight dimensions, require integer squared distances only on the vertical projection initially. At each vertical position take its horizontal points and the horizontal points at unit vertical steps. One of the following tests suffices, chosen separately at each position.

* All these points are on a copy of $E=E_8/\sqrt2$. After one shift, every position on the neighboring rows has odd squared norm or is zero modulo $2E$. The current row's own residues are arbitrary.
* The same grid condition holds and the neighboring rows together use at most eight residues modulo $2E$. With no horizontal repetitions among them, twelve suffice.
* All the horizontal positions under consideration lie on a copy of $E_8$.
* There are no neighboring rows at unit distance.

Then the number density at separation two is at most $1/16$, sharp. There is no common orientation required among the horizontal tests and no periods are needed. Section 4 gives a finite graph criterion for other sets of residues. Proposition 2 allows positive excess at some positions if compensated in the weighted average.

The new geometric input is an elementary trace inequality. It gives the precise factor of two between two kinds of shell positions. A vector-valued use of a positive root operator handles the complementary even case. The finite calculations used in the proof are those of the [weighted estimate](../roots/README.md), with two standard-library implementations. No solver is required.

The [odd-position spectral experiment](odd.py) and [outer-shell relaxation](joint.py) are independent numerical diagnostics. Run with the environment below for the two logs. The latter requires CVXPY and SciPy in addition to NumPy.

~~~sh
export OPENBLAS_NUM_THREADS=1
PYTHONPATH=../torus python3 -B odd.py
PYTHONPATH=../../outer python3 -B joint.py
~~~

Neither experiment is used as a proof. A mixed set of labels need not pass the residue test and these arguments do not give general optimality.
## A row can have too many neighbors

[Two-page counterexample](excessrow.pdf) · [Binary words](binary144.txt) · [Direct check](words.py) · [Alternative coordinates](check144.py)

The ratio $(16a+b)/V$ of the row count to the horizontal volume can approach **9/8** even at an occupied row. The neighboring rows of the example are well within the bound. At the smallest period shown, the central row gives 790 against 768, and the sum of the row counts weighted by their occupancies gives 384462 against 595200. Thus the averaged question in Proposition 2 of the positive result survives this example.

~~~sh
python3 -ISB words.py | diff -u words.log -
python3 -ISB check144.py | diff -u check144.log -
~~~

The sign search is optional. The first experiment [pack.cc](pack.cc) used pairs only and stalled at 64 positions, exactly the target. [spack.cc](spack.cc) allows singles as well and quickly finds 144 signed marks. Their geometry on two orthonormal bases in four dimensions is exactly Hamming distance on four coordinates. The input in the short paper uses this simpler presentation. No optimality claim about the size of a length-twelve code is required. With GCC on this system the following commands reproduce the chosen solution.

~~~sh
tmp=$(mktemp -d)
g++ -std=c++17 -O3 spack.cc -o "$tmp/spack"
"$tmp/spack" 3 2048 46 77 4000 | tail -1 | cut -d' ' -f3- | diff -u code144.txt -
~~~

The earlier [pair relaxation](blank.py) is only a numerical screen of an empty row. With the quotient groups of [the small-period test](../torus/README.md) it usually leaves room above the target. Use NumPy and SciPy with PYTHONPATH set to ../torus and ../../outer. Its four columns are unrestricted, even total squares, paired directions, and paired with even total squares.
[Symmetrizing the example](symmetry.md) gives equal limiting weights at every one of the 240 unit steps even with limiting central occupancy arbitrarily close to full. A deficit that is quadratic in the missing central weight cannot repair the separate row estimate.
