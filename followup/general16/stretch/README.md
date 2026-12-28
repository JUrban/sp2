# Deforming contact designs in dimension sixteen

[Seven-page proof](stretch.pdf) · [LaTeX](stretch.tex) · [Rational inequalities](bounds.py) · [Contact moments](check.py) · [Earlier perturbation theorem](../korn/korn.pdf) · [The examples](../reflectcode/primal/README.md)

**A determinant test.** If the directions of some length-two contacts support a weighted spherical 6-design, an invertible linear change that preserves separation has absolute determinant at least one whenever its ratio of largest to smallest singular value is at most 1.86. Only isometries give equality. Any one complete Barnes–Wall contact star suffices. Theorem 1 gives the quantitative penalty and requires only the directions of the design. This result uses no packing classification.

**Independent displacements.** Suppose a periodic reference has even squared distances, separation at least two and volume per site sixteen. Give its sites new positions at separation at least two. For every original contact vector the new vector must agree to within 0.01 in Euclidean norm with its image under one common linear map, of ratio at most 1.80. Then the upper number density is at most 1/16. This includes nonlattice references and nonperiodic placements. There is no bound required on the displacement of any individual site. The proof uses the earlier perturbation theorem and the contact description of the reference models.

**Other models.** For the six-site example in binary rank five, all linear changes with ratio at most 1.44 give volume per site greater than 16.05 if they preserve separation. With the same contact errors as above, ratio 1.38 suffices. See Theorem 3 for all five models. The estimates apply to the given constructions. For instance these arguments leave open whether the six-site code admits a different metric with volume below sixteen.

## Reproduction

Run in this directory with assertions enabled.

~~~sh
python -ISB bounds.py
python -IB check.py
~~~

Compare [bounds.log](bounds.log) and [check.log](check.log). The first uses only standard Python and proves the real-variable estimates by subdivision. The second uses NumPy and python-flint and reads [the enumeration](../reflectcode/limit/check.py) and its neighboring matrix file. It checks full characteristic polynomials over the integers and sixth moment identities by tensor norms. Its matrix products use signed integer arithmetic. With at most 17,280 rows of entries at most four in absolute value, the raw fourth moment entries are bounded by $2\cdot17280\cdot4^4$. The pairwise inner products have absolute value at most sixteen. Their sixth powers fit signed 32-bit integers and the complete sum fits signed 64-bit integers. The printed scaled mean is for display only.
