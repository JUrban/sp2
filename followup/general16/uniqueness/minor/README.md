# A determinant test for common contacts

[Five-page paper](minor.pdf) · [LaTeX](minor.tex) · [Arithmetic](check.py) · [Log](check.log) · [Plan](plan.md)

At squared distance between 6.35 and 6.56, two centers can have at most 52 common contacts **if the mutual distances of those contacts are restricted to 2, 2.52, 2.56, 2.88 and 2.92**. There is no assumption on distances above 3.11. The proof reduces a distance matrix modulo 399. It compares an upper bound on a determinant with the divisor forced by dimension. Pages 2–3 contain the entire argument, including a version allowing very small errors. The exact case needs no computation beyond small integer powers.

[The seven-radius witness](../cyclic/README.md) would need over 66.26 common contacts at distance 2.52 and over 57.80 at distance 2.56. Its pair data force the five-distance restriction, so either count is impossible. The continuous inequality on page 4 applies to arbitrary packings and charges for violations of the distance list. It excludes this distribution even in a limit. The earlier [rigidity argument](../../round/rigid/README.md) uses less information about the test distribution.

The proof uses ranks of actual configurations. It does not imply a bound for unrestricted density or a contradiction to all positive four-point data.

For a replay with standard Python run the following in this directory.

~~~sh
python -ISB check.py | diff - check.log
~~~

This checks the numerical implications in the proof, using [the input to the three-point paper](../cyclic/data.txt) in the last step. It also checks the five-degree coefficient expansion needed in the count of possible anchor pairs.
