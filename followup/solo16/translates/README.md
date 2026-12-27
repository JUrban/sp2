# Two translates and three layers

The [seven-page parity proof](allowance/allowance.pdf) and [verification guide](allowance/README.md) exclude improvement over Barnes–Wall when $\operatorname{dist}(2t,L)^2\ge 3.23460$. For three translates in arithmetic progression they give the strict upper bound **0.0161910019996740**. No lattice optimality result is used.

## Earlier bounds

Read the [six-page proof](translates.pdf). Work with minimum distance two and two distinct full translates $L$ and $t+L$. The parameter in the first column is a **lower bound** for $\operatorname{dist}(2t,L)^2/4$. Each entry bounds the density of the two translates.

| Lower bound | Strict upper bound | Certificate |
| ---: | ---: | --- |
| 0.862 | 0.014675721062711 | [ac862.json](ac862.json) |
| 0.875 | 0.014234574086883 | [ac875.json](ac875.json) |
| 0.878 | 0.014340928143908 | [ac878.json](ac878.json) |
| 0.89 | 0.014004574923074 | [ac89.json](ac89.json) |
| 0.91 | 0.014669344174468 | [pt91.json](pt91.json) |
| 0.92 | 0.014697274399178 | [pt92.json](pt92.json) |
| 0.93 | 0.014649135095358 | [pt93.json](pt93.json) |
| 1 | 0.013414556925697 | [full.json](full.json) |
| 1 | 0.013135459590717 | [full69.json](full69.json) |
| 1 | 0.011950629893852 | [act1.json](act1.json) |
| 1 | 0.011414608773013 | [ac100.json](ac100.json) |
| 1 | 0.011086909386937 | [ac100b.json](ac100b.json) |

The rows with certificate names starting with ac use [angular inequalities on all three layers](third.md), checked by `python -B active.py act1.json` and `python -B active_cross.py act1.json`. Compare [the first result](act1.log) and [the other computation](act1-cross.log).

Thus the union of **three** distinct translates $L,t+L,2t+L$ in a packing has density less than 0.0166303640804055. These conclusions use neither the lattice theorem nor the stability theorem.

The files pt91 and full69 use Proposition 5 unchanged and rerun the tests of Section 4 with $k=7$ and $p=6$. The former uses $d=65$ and six frequency intervals. The latter uses $d=69$ and eight frequency intervals. The Bernstein degree for the triangle tests in the first checker is 19. The three original rows remain for replay of the paper.

The [stability argument](../sparse/README.md) gives the sharp Barnes–Wall upper bound for two translates when $\operatorname{dist}(2t,L)\le0.116$, and for three translates in progression when $\operatorname{dist}(3t,L)\le0.087$.

## Replay

From this directory, with Python 3, python-flint and NumPy, run the following. Both scripts should finish successfully for each record. Keep the parent and sibling directories in place. The [first implementation](check.py) uses shared routines from the cyclic and parity checks. The [second](crosscheck.py) uses a separate set of cross-check routines. Both were written as part of this project and are open for review.

~~~sh
for f in pt91 pt92 pt93 full full69
do
    python -B check.py "$f.json" || exit 1
    python -B crosscheck.py "$f.json" || exit 1
done
~~~

For the angular extension use the following loop.

~~~sh
for f in act1 ac89 ac878 ac875 ac862 ac100 ac100b
do
    python -B active.py "$f.json" || exit 1
    python -B active_cross.py "$f.json" || exit 1
    python -B search/active_export.py "search/$f" "$f-remake.json"
    cmp "$f.json" "$f-remake.json" || exit 1
done
~~~

Files with the same base name ending in .log and -cross.log contain the outputs. The earlier records large, near and one have weaker bounds and can be replayed the same way.

## Search

The proof needs only the JSON data. Recreate them from the saved solutions with NumPy as follows.

~~~sh
for f in pt91 pt92 pt93 full full69
do
    python -B search/export.py "search/$f" "$f-remake.json"
    cmp "$f.json" "$f-remake.json" || exit 1
done
~~~

To search from the saved grids, install SciPy, CVXPY and CVXOPT as well. This example starts at the last grid for 0.92 with degree 59 and block parameters 6 and 6. The grids were obtained by repeatedly adding points with near-maximal residuals. Use NF=4 for pt93 and full, NF=6 for pt91 and NF=8 for full69. The search tolerances and floating-point algorithm can vary. Any new proposal requires its own exact checks.

~~~sh
cd search
export PYTHONPATH=$(cd ../.. && pwd):$(cd ../../cyclic/search && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
for f in tp tpfast ../../cyclic/search/kdy
do
    g++ -O3 -march=native -ffast-math -fPIC -shared "$f.cc" -o "$f.so" || exit 1
done
INIT=pt92 IT=3 DENSE=51 NF=6 TE=8.e-5 SE=7.e-6 RE=6.e-7 python -Bu bnew.py .92 59 6 6 fresh
python -B export.py fresh fresh.json
python -B ../check.py fresh.json
python -B ../crosscheck.py fresh.json
~~~

See [the development notes](plan.md) for other exploratory variants.
