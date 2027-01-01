# Eight periods of small index

[Seven-page proof](smallperiods.pdf) · [LaTeX](smallperiods.tex) · [First check](check.py) · [Second check](second.cc) · [Kernel data](matrices/)

In dimension sixteen let the first eight coordinates of all centers lie in $E_8/\sqrt2$. Require horizontal periods $\sqrt2 J$, for any sublattice $J$ of $E_8$ of index at most four, and integer squared distances on the complementary projection. Upper uniform number density at separation two is then at most $1/16$, with equality possible. No vertical periods are needed. The index-three and index-four cases extend the period range of the [two-sheet theorem](../projected8.pdf), which allows arbitrary real first coordinates at index two. Both odd residues are allowed in the projected squared distances.

Count each vertical position once for each horizontal orbit above it. At a position of multiplicity $m>0$ the count $m+d/16$ is at most the index, where $d$ counts all neighbors at projected distance one. The [weighted estimate](../roots/weighted8.pdf) converts this into the density bound. In particular no tests at vacant positions are required. The proof gives additional information on the vertical multiset at periodic equality.

## Recheck the new certificates

Run in this directory with Python 3.10 or later, NumPy available to the first implementation and C++17 with 128-bit integer support to the second. Keep assertions enabled.

~~~sh
set -eo pipefail
python3 -IB check.py | diff -u check.log -
tmp=$(mktemp -d)
g++ -std=c++17 -O3 second.cc -o "$tmp/second"
python3 -ISB unpack.py | "$tmp/second" | diff -u second.log -
~~~

The two implementations start from the same integer arrays and use different coordinates, isometry generators, quotient encodings and product calculations. Each covers 46,715 subgroups. The two logs list the slacks after multiplying by $84\cdot10^{12}$. The case numbers and the formula for the matrices are specified in the paper. To check the weighted estimate, follow the [adjacent instructions](../roots/README.md).

## Discovery only

* The [initial route](proof.md) treats the index-four case with an extra clique test. The weighted estimate supersedes that step. The [preliminary determinant checks](systems.py) go with this earlier route.
* The numerical search uses the horizontal symmetries in [quot.py](quot.py), the real block calculation in [ew.py](../../outer/ew.py) and the harmonics routine in [triangle.py](../../outer/triangle.py). The corrected model in [assign.py](assign.py) allows two opposite unit directions at the same horizontal label. The first numerical version in 1ef53b6f erroneously charged that pair to the diagonal count. The exact checker detected this. All published arrays and checks here use the corrected normalization.
* For an optional rerun with NumPy, SciPy, CVXPY and Clarabel, use the commands below from this directory. The floating-point search can vary with the installation. The files it generates should be tested independently. The stored certificates have no solver dependency.

~~~sh
here=$PWD
tmp=$(mktemp -d)
cd "$tmp"
mkdir matrices
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PYTHONPATH="$here/../../outer" python3 "$here/roundoff.py" {0..14}
cp "$here/check.py" .
python3 -IB check.py
~~~

The general packing problem and even the problem on two scaled copies of $E_8$ with no horizontal periods remain open here.
