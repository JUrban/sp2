# Why six points can miss what four points see

[Eight-page proof](holes.pdf) · [LaTeX](holes.tex) · [Arithmetic check](audit.py) · [Output](audit.log) · [Plan](plan.md)

[A degree-ten selector](axes/tenth/README.md) recovers the stronger value with just two displacement shells, without knowing the orientation. Endpoint degree nine lets the marked obstruction at six points survive, even at unbounded range. [Numerical midpoint experiments](axes/README.md) helped identify the missing information.

**For arbitrary 16-dimensional packings, the Euclidean $k$-point bounds of [Cohn, de Laat and Salmon, Definition 2.2](https://arxiv.org/abs/2206.15373) cannot certify the Barnes–Wall density through $k=6$.** These tests use all positive semidefinite kernels in two variables after fixing any set of at most $k-2$ marks. There is no cutoff in degree or range. The result also applies on every compact region after normalizing by volume.

| Points | Formal number of labels | Rigorous lower bound on method divided by Barnes–Wall density |
|---|---:|---:|
| 2 or 3 | 16 | 1.601806640625 |
| 4 or 5 | 12 | 1.20135498046875 |
| 6 | 10 | 1.001129150390625 |

The ratios are exact. Each number limits an upper bound method. The construction provides no denser packing. The three-point value is greater than the [unrestricted upper bound in this project](../../tapered/README.md), which uses other inequalities. The proof here strengthens the [earlier three-point obstruction](../cyclic/README.md) with a substantially simpler witness.

**One graph.** Enlarge both Barnes–Wall and its reciprocal by $2/\sqrt3$. Take the 256 cosets of the smaller set in the larger. A pair of different cosets can coexist exactly when their difference has odd squared norm before scaling. This gives a graph on an eight-dimensional binary quadratic space. At most nine labels really fit. Density $1/16$ in centers needs $65536/6561$, just under ten. The moment of any affinely independent clique depends only on its size, and every dependent clique has weight zero in the three constructions. Four pages suffice for the Euclidean theorem.

**A stronger four-point test.** On this graph the exact maxima at two through seven points are 16, 16, 12, 12, 10 and 9 in the marked formulation of Section 2. Allowing squares of arbitrary quadratic expressions in the occupations gives the exact maximum $(7+\sqrt{145})/2=9.520797\ldots$ at four points. This upper bound does not assume a fixed number of labels. It is proved only on the finite graph. Whether unrestricted squares of pairs suffice for arbitrary Euclidean packings is open here.

[A converse for arbitrary Euclidean data](mesh/README.md) shows that any strict excess in the marked or strong tests admits a finite rational periodic witness at the same order. The graph may need to change.

### What the stronger Euclidean test sees

[The direct Euclidean proof](product/wave/README.md) computes the exact value of the stronger relaxation for the two supports of these examples, without a prescribed grid, label system or mixture of orientations. On this class the upper density in that relaxation is less than 95.32% of Barnes–Wall. See also the [orientation test](rotate/README.md), the [binary quadratic argument](product/README.md) and the [version for actual packings](product/spectral/README.md).

[Separation of the two spectra](mixture/README.md) treats the union of the supports of Barnes–Wall and the six-point obstruction. It gives the sharp upper bound there for actual configurations and their limiting pair measures. It leaves unrestricted distances open.

**[The sharp four-point result on the union of both families](mixture/swap/README.md)** uses no underlying set. This same optimization problem has Barnes–Wall itself as an optimizer in the stronger test and admits the strict obstruction above in the ordinary marked test through six points. [Final bound and penalty](mixture/swap/trio/trace/split/sharp/README.md)

[Adding frequencies](product/window/README.md) gives a necessary spectral condition to improve the full four-point example on the same grid. On the 65,536-vertex quotient with periods twice the grid every maximizer lifts from the smaller graph.

### Reproduce

No code is needed for either proof. Run the independent arithmetic check with Python 3.10+ and assertions enabled.

~~~sh
python3 -ISB audit.py
~~~

It constructs the extension graphs from the definition, tests all marked covariance ranks with integers, constructs the pair matrices by directly identifying repeated and incompatible labels and checks positivity and the dual identity with integer arithmetic in $\mathbb Z[\sqrt{145}]$. As in the proof it uses one representative per symmetry class of marks or translation characters. All papers in this project are research drafts for review.
