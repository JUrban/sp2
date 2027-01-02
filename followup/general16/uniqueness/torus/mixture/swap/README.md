# Separating two kinds of shell data through four points

[Six-page first step](swap.pdf) · [LaTeX](swap.tex) · [Original plan](plan.md) · **[Final theorem and arithmetic checks](trio/trace/split/sharp/README.md)**

This is the proof route for four-point data on the union of the Barnes–Wall shells and those of the [six-point obstruction](../../README.md). The [earlier result](../README.md) for configurations uses a common lattice and two finite Fourier transforms. The following argument requires only moment positivity and the two support conditions. It allows fully averaged orientations.

Use minimum distance $\sqrt3$. Row A has integer squared distances and integer squared frequencies. Row B has squared distances in $(3/2)\mathbb Z$ and squared frequencies in $(4/3)\mathbb Z$. The initial assumptions use the union in each column. The common sets are $3\mathbb Z$ and $4\mathbb Z$ respectively. An edge or frequency is called A or B when it is exclusive to that row.

| Step | Result and delicate point |
|---|---|
| 1 · [Exchanging coordinates](swap.pdf) | Two sites force conditional mass one at both exchanged sites. Compare the atoms by Fourier propagation. In the disjoint-edge argument keep both terms of the shifted measure. They have disjoint residues, and a translation preserving the residues would have to negate the measure. No tuple through four points contains both types of edge. A B edge forces the other two frequencies into row B. |
| 2 · [Frequency triangles](trio/trio.pdf) | Two parity constraints permit a half step in a frequency shift. The conditional count reflects about either mark in one case. A second reflection kills the remaining difference. This separates every frequency triangle and yields an orthogonal decomposition of rooted counts. |
| 3 · [Positive trace](trio/trace/trace.pdf) | At any three marks containing an A edge the value from one B frequency shell is the same at each mark in conditional expectation. Test the triangle decomposition with one extra low-frequency count. A localized square then excludes each B frequency at an A edge. |
| 4 · [Splitting the moments](trio/trace/split/split.pdf) | In the space of pair counts the two types are orthogonal and exhaustive. For pairs crossing the two factors, use uniqueness in a free slot plus the two marked spectral statements. Both square tests split. The fourth pieces may still be signed distributions. |
| 5 · [Averaged positivity and the density bound](trio/trace/split/sharp/sharp.pdf) | A Jacobi transformation at two cusps recovers positivity of every broad parity pattern. A second use of marked squares replaces a deletion on quadruples. The [integral-shell calculation](../../product/wave/README.md) now gives a strict density penalty on row A, and the bound on the union is sharp. |

The initial proof works for arbitrary odd modulus $m\ge3$ in dimensions divisible by eight. Its third planned step in [plan.md](plan.md) was corrected during the derivation. The second paper settles all $m\ge5$ in dimension sixteen. The last three papers address $m=3$, where the six-point example is possible.

**Scope.** These are proofs under support hypotheses. Nothing yet forces those hypotheses for arbitrary high-density packings. A useful review would concentrate first on passing null counts to conditional measures, the frequency half step, the positivity with a low-frequency insertion, and what is retained under the splitting. No enumeration or numerical optimization enters the proofs.
