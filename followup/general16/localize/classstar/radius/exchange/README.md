# Charging one pair at squared distance five

[Five-page paper](sixsets.pdf) · [LaTeX](sixsets.tex) · [Attainment](example.py)

At one fixed root count sites on the third shell pairing to 3/2 and 1, with weights six and one respectively. The target 96 fails. There is an example of weight **102**, with seven sites of weight six and sixty sites of weight one. When the second group occupies at most six supports in the indicated coordinates, the full charge is bounded by 96 plus the number of unordered pairs at squared distance five in the first group, capped at six extra units. Both terms are sharp.

The support condition concerns a single root. The [outer-only theorem](../../../../sparsegrid/star/README.md) already handles the sum over the full frame. The price here keeps track of individual exclusions. This partial estimate leaves the mixed and unrestricted problems open.

Run in this directory using Python 3.10 or later and a C++20 compiler. The two exhaustive checks of Lemma 2 use different implementations. The first uses cube symmetries, the second tests all 6,922,272 candidate prefix subsets without symmetry reduction.

~~~sh
set -eo pipefail
python3 -ISB example.py | diff -u example.log -
python3 -ISB cube.py | diff -u cube.log -
g++ -std=c++20 -O2 -fsanitize=undefined -fno-sanitize-recover=all -D_GLIBCXX_ASSERTIONS full.cpp -o /tmp/cube16
/tmp/cube16 | diff -u full.log -
~~~
