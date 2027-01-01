# The short window with a frame or up to three outer exceptions

[Nine-page proof](frame.pdf) · [LaTeX](frame.tex) · [Rational check](check.py) · [Log](check.log) · [Original plan](plan.md)

At a grid site let $m$ and $n$ count centers at squared distances two and three respectively. A phase is a coset of Barnes–Wall in its reciprocal grid. A frame here consists of one root on each of the sixteen orthogonal axes in a single phase, with the signs chosen arbitrarily.

* **Window optimum in two cases.** The inequality $256m+15n\le8192$ holds whenever the inner roots contain a frame, with all the other roots and outer points unrestricted. It also holds with unrestricted inner roots if at most three outer points are outside some common phase. The [examples](../../../localize/classstar/radius/scan/split/README.md) force this weighting and show that the optimum for this family of local tests is $497/2$. Computing the fractional chromatic number without either assumption remains open.
* **Sharp density in a subclass.** If the inner set consists of a frame with any number of its opposites, or of a frame with one root having negative half products with all of it, the [pair transfer](../README.md) holds with unrestricted outer points. This includes the extremal 17-root example. These are local conditions which can vary among sites and be combined with the other transfer results. The exact statement is on page 9.
* **A useful step.** An outer point of integral products encodes a six-set. Six-sets use up capacity in the codes of length fifteen that count the other outer points. A nearly full code extends uniquely to sixteen words. Where the missing word can have plus signs then limits how many other codes can be nearly full.

Run `python3 -ISB check.py | diff -u check.log -` with Python 3.10+ and its standard library. The arithmetic comparisons used on page 6 are independent of any optimization or external datasets.

For unrestricted occupancy the [marked contact theorem](../../marked/README.md) beats what *any* linear test on these two shells can give. None of these grid estimates singles out positions for arbitrary Euclidean packings.
