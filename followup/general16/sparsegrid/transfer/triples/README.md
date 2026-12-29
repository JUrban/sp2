# All even squared distances involving the outer shell

[Nine-page proof](outer.pdf) · [TeX](outer.tex) · [Earlier word argument](../words/README.md) · [Transfer method](../README.md)

At a site of the reciprocal of Barnes–Wall count $m$ and $n$ centers of a unit ball packing on this grid with squared distances two and three respectively. Let $a$ count unordered pairs of inner centers at squared distance five. Suppose the outer centers have even squared distances to each other and to the inner centers. Then

$$
                      16m+n-a\le512.
$$

This places no condition on the inner pairs beyond separation. The [examples](../../mixed/README.md) with $a$ as high as sixteen show that the coefficient of $a$ cannot be reduced.

The proof splits according to the affine dimension of the outer labels modulo Barnes–Wall. The [single coset](../transfer.pdf) has dimension zero. [Two blocks and repeated words](../words/words.pdf#page=4) handle dimension three. The two intermediate cases are new here.

* [Pages 3–4](outer.pdf#page=3) partition all candidate outer points into sixteen six-dimensional cubes. Each relevant inner point removes a three-dimensional face. Two faces can meet at only one vertex and every meeting spends a distinct pair from $a$. A matching in the remaining cube gives the count.
* [Pages 5–8](outer.pdf#page=5) partition the candidate outer points into four layers of triples of signed axes in dimension four. Each inner point imposes a restriction in two layers. Each inner pair charged occurs together in only one layer. The main count in each layer either follows directly or uses a covering table.
* [Page 9](outer.pdf#page=9) gives a conditional sharp density theorem. It leaves open the full reciprocal grid, and the general packing problem.

Run the two checks from this directory. They need only Python 3.10 or later with the standard library. The [first](cube.py) checks matching edges directly. The [second](check.py) uses the [tables](tables.xz), expands symmetry images and checks every extension of four starting triples. Its 1444 records have 403404 nonzero integer prices. [Matching log](cube.log) · [Covering log](check.log).

~~~bash
python3 -IS cube.py
python3 -IS check.py
~~~

The [optional refit](refit.py) uses NumPy and SciPy to find the covers. It looks for one representative per orbit under the group fixing each starting triple. It uses floating point linear programming and rounds nonzero prices up to the next multiple of $1/10000$. Each result still needs verification. To replay it in a temporary directory, run

~~~bash
set -eo pipefail
tmp=$(mktemp -d)
cp check.py refit.py "$tmp"
cd "$tmp"
OPENBLAS_NUM_THREADS=1 python3 -B refit.py | xz > tables.xz
python3 -IS check.py
~~~
A fresh refit followed by the exact check reproduced all 1444 records on 29 December 2026. SHA-256 of the uncompressed table was `195cea74f270b774cea9089faf6a528d9e23ec719e917b59b26c123fffa0e8ff`.
