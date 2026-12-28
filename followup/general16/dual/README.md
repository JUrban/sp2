# Reciprocal integrality

[Paper](dual.pdf) · [Source](dual.tex) · [Arithmetic](check.py) · [Log](check.log)

**Embedding theorem.** Every even lattice of rank sixteen with minimum dual squared length at least two embeds in an even unimodular lattice of the same rank. The proof uses harmonic polynomial sums in individual dual cosets. If the last possible even extension has nontrivial discriminant group, every coset shell of positive radius is a spherical 4-design. The two possible shortest-shell tests both give contradictions.

**Application.** Let the centers of a unit ball packing be a union of arbitrary translates of a common period lattice. Assume all squared lengths below 12.5 in the reciprocal lattice are integers. The resulting classification gives the sharp bound and all possibilities for the translates. This examines the whole reciprocal lattice. See the [other paper](../visible/README.md) for a condition on only the visible frequencies.

Run `python -B check.py` here with SymPy. It verifies the polynomial and signs, the elementary volume constants, the torus test function and the two examples of binary spaces. The proof does not depend on running code.
