# Rigidity on seven Barnes–Wall phases

[Proof](sevenfull.pdf) · [LaTeX](sevenfull.tex) · [Orbit verifier](verify.py) · [Input representatives](seven) · [Log](verify.log)

For unit ball packings on the reciprocal Barnes–Wall grid, all selected-phase counts being full forces a reference on any seven labels. This statement needs no periodicity. At periodic equality the packing has all periods in $2B$ and even squared distances. A phase is one translate of $B$ in its dual.

This extends the stability assertion in [the earlier density proof](../phasecover.pdf) from five to seven phases. Two consequences for varying patches are immediate.

* On one grid the [fixed-radius theorem](../../../glue/gluing.pdf) now permits eight local phases, or the even set of 136 labels. The local stability estimate holds with seven local phases. Globally all labels may occur.
* In arbitrary Euclidean space, sites exceeding the signed threshold can be covered using up to seven approximate phases on a grid chosen independently at each site. This strengthens the [moving grid theorem](../../../glue/moving/moving.pdf). The tolerances are existential.

The full-grid and unrestricted packing problems remain open. The density-only bound on any eleven phases appears in [a separate paper](../eight/nomate/eleven.pdf).

## Key argument

Use the equation for every individual candidate in the outer shell, even in a full receiver with no outer sites occupied. A projection identity determines its right side from the inner sites of odd difference to the mark. On subtracting a translated row, antipodal choices on the shell give a Gram matrix read directly from the odd adjacency graph. This forces frame periods of the *difference*. A second step, averaging on lines and using a binary Fourier expansion, gives the actual periods. Its integer step is the decomposition of a zero-one vector into functions of two block partitions by alternating potentials.

## Replay

The new check takes about a second with Python 3.10+ and the standard library. The second command is an optional direct geometric test of the joint projections for one outer label.

~~~sh
python3 -ISB verify.py | diff -u verify.log -
python3 -ISB incidence.py | diff -u incidence.log -
~~~

The representatives were generated with the [eleven-phase orbit code](../eight/nomate/blocks/orbits.cpp) at size seven. To make coverage independent of that search the verifier checks pairwise inequivalence and sums all orbit sizes to the binomial coefficient. The planning scripts test.py and iterate.py are exploratory, superseded by verify.py.

The proof also uses previously verified inputs. These are the [selected counts](../phasecover.pdf), the [even-set argument](../../../../sparsegrid/even/even.pdf) and the [doubled period cell](../../../../sparsegrid/torus.pdf). For just six classes it uses the [two-block Fourier theorem](../../../../integer/sections/twolayer/lift/deeper/README.md) and [the intermediate cells](../../../../sparsegrid/periods/README.md). The commands below start at the general16 directory, with C++20 and the project Python environment. The last three integer transforms use several GB of RAM. See the linked guides for dependencies and the fuller tests.

~~~sh
(cd sparsegrid && g++ -std=c++20 -O3 check.cc -o /tmp/torus16 && /tmp/torus16 | diff -u check.log -)
(cd integer/sections/twolayer/lift/deeper && python3 -SB zeros.py | diff -u zeros.log -)
(cd integer/sections/twolayer/lift/deeper && python3 -I independent.py | diff -u independent.log -)
(cd sparsegrid/periods && python3 -B check.py 3c 4e 4h)
~~~
