# A total bound on odd chords of a star

[Six-page proof](sums.pdf) · [LaTeX](sums.tex) · [Initial plan](plan.md) · [Line graph argument](../rectangles/README.md)

Among the squared distances between balls touching one center in dimension sixteen, allow all the even integers and seven. The binary rank is the rank of the adjacency matrix at seven over the two-element field. Count points with opposites individually, twice per opposite pair.

| Binary rank | Ordered pairs at seven, at most | Sufficient for fewer than 4320 contacts |
|---:|---:|---|
| 6 | 235200 | at most 2712 points with opposites |
| 8 | 600000 | at most 218 points with opposites |

The bounds on the number of ordered pairs need no hypothesis on opposites. In particular these results exclude the full-cap model in [this test](../../experiments/eight/README.md) at 4320 or more contacts for both ranks. Eight long neighbors per point imply no opposites. The results leave open stars with other distributions of distances or other ranks. See Section 6 for an application with a distance rule on the rest of the packing.

## Proof checks

Run in this directory with Python 3.10 or later. No external Python dependencies for the four checks. Retain the relative path to [profiles.py](../rectangles/profiles.py) for the first angular verification.

~~~sh
set -eo pipefail
for s in small check sections audit
do
    python3 -ISB "$s.py" | diff -u "$s.log" -
done
~~~

* [Small affine sections](small.py) and [second enumeration](sections.py). The first uses a Gram matrix at an anchor, the second the negative half squared distances at a shortest edge. The two clique searches cover 196972 and 254461 cases for a fourth coordinate, including groups disposed of by counting candidates. The bound in affine dimension four is 13, possible only at squared offset 2/5.
* [First verification](check.py) and [alternate verification](audit.py). The data are the [offset cuts](levels.py), [angular polynomials](caps.json) and [costs at each label](transfer.json). The first program uses 1278 subintervals for 338 angular bounds and the second bisects the arguments once more. Both check each of the two tables of prices with exact arithmetic. The geometric deductions are in the paper.
* To rediscover the tables in a separate copy use [find.py](find.py) then [prices.py](prices.py) with NumPy and SciPy. The first uses fourteen workers. The data can vary with solver version.
