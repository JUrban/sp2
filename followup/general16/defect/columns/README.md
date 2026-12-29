# A sharp bound with odd squared distances on a contact sphere

**[Proof, eight pages](binary.pdf)** · [Source](binary.tex)

See also the [density theorem](odd/README.md), which uses this result at every site, and [the extension to mixed tests](axial/README.md), which confines the extra checks above ten to pairs in large contact sets.

Take vectors of norm two in dimension sixteen. Allow all integer squared distances between distinct vectors from four through sixteen except five, seven and nine. The size $n$ is at most 4320 and

$$n(4320-n)\ge 150\,\#\{x:-x\text{ is missing}\}.$$

At 4320 the vectors have their opposites, all products are integral, and after scaling they form a spherical 7-design. At 4319 there is a unique completion. This adds squared distance eleven to the [earlier contact test](../shorter/README.md) at the expense of requiring integer squared distances above ten. A purely local result. It covers neither arbitrary contact sets nor the corresponding density question on its own.

The key is a trade between two ranks over the binary field. Twice the Gram matrix detects the nonintegral products. The ordinary Gram matrix on paired lines lives on the radical of that first form. A [Walsh inequality](simple.md) puts the first rank at most eight once there are 3082 paired vectors. We test that rank by choosing a random order of the rows. A cap containing few nonintegral pairs can have only about half the rank in rows that are first to witness a nonintegral product. Four versions of this estimate combine with angular positivity and a price for any unit vector in the integer span.

## Repeat the proof checks

Use Python 3.11 or later with assertions enabled in this directory. The programs need only the standard library and the adjacent file [caps.py](../order/caps.py). A complete replay is

```sh
set -eu
python -SB simple.py | diff -u simple.log -
python -SB polar.py | diff -u polar.log -
python -SB conditional.py | diff -u conditional.log -
python -SB test_binary.py | diff -u primary.log -
python -SB cross_binary.py | diff -u secondary.log -
```

[marks.json](marks.json) lists integer height rules. [polar.py](polar.py) uses a polar upper sum and [conditional.py](conditional.py) conditions on one coordinate. [projections.json](projections.json) holds 38 records with integer entries. [test_binary.py](test_binary.py) uses endpoint convexity, a recurrence and 3746 sorted triples. [cross_binary.py](cross_binary.py) tests all 8640 branches, an explicit polynomial expansion and 16512 ordered triples. The smallest certified rate is above 150.5745.

The [height optimizer](propose.py) and [kernel optimizer](fit_binary.py) are optional discovery code. In the full repository use NumPy, SciPy, CVXPY and Clarabel. To repeat the searches in a separate directory run the scripts by path, the first with no arguments, the second with `--tables`. They write `proposed.json` and `projections.json` to the current directory. Uncertified energy modes are experiments with earlier two-shell polynomials in the full repository. The [plan](plan.md) and [binary labels](labels.md) record the starting ideas.
