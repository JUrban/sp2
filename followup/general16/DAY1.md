# First-day checkpoint for the December 28–30 run

December 29, 2026, 18:50 UTC · From `28063b2` through `d7c5e55` on `research/solo16` · [Map](map.pdf) · [Proof index](README.md) · [Notebook](NOTEBOOK.md) · [Questions](QUESTIONS.md)

**General optimality in dimension sixteen is open.** Our [unrestricted density bound](flat/README.md) is unchanged at $0.022428351631302$, about 52.49% above $\pi^8/(16\cdot8!)$. I do not have a chain of arguments that closes the gap. The earlier [lattice proof](../solo16/single/README.md) is a separate claim for review. Nonlattice packings at the target density exist. A denser packing is not excluded.

## Three results I would put first for review

| Result | Scope and evidence | What it leaves open |
|---|---|---|
| [At most 6999 contacts](angular/record/README.md) | Arbitrary kissing configurations in sixteen dimensions. Two subdivisions pass on the same integer certificate. [Kravatskiy's published method and witness](angular/plan.md) are the starting point. [Cohn's table](https://cohn.mit.edu/kissing-numbers/) listed 7117 when rechecked on December 29. | 4320 is attained. Exact kissing bounds have limited direct effect on density. |
| [A gap of more than 3.2%](uniqueness/cyclic/README.md) | The untruncated cyclic Euclidean three-point bound of [Cohn, de Laat and Salmon, Definition 2.2](https://arxiv.org/abs/2206.15373), including every cutoff. The witness passes two arithmetic implementations. | It does not arise from packings. A [determinant bound](uniqueness/minor/README.md) and [rigidity](round/rigid/README.md) detect the obstruction. The [four-point failure](uniqueness/four/README.md) concerns a specific attempted extension only. |
| [Minimum second moment through twice the dimension](angular/finite/README.md) | All $3\le d\le16$, $1\le m\le2d$. Unique minimizers and explicit linear stability. A stress argument handles two affine dependencies, and 26,267 finite checks handle the next case. From there one deletion suffices. | This is the finite cluster problem. Its solutions do not control the average density of arbitrarily many balls. |

All three claims await independent mathematical review. A successful replay checks the encoded inequalities. It cannot certify the reductions to those inequalities. I have not claimed historical priority.

## How close are the sharp density results?

* [One missing neighbor](round/missing/README.md) needs a nonempty subset with 4319 near contacts per site within the subset and near-integral products. The local rounding tolerance is explicit. Finite pieces can miss the subset condition completely.
* [Local distances](defect/shorter/README.md) needs only $4,6,8$ below squared distance ten. At centers with more than 3900 contacts it further excludes $(10,11.6)$ between contacts. The allowed positive tolerance in the robust version is existential.
* [Finite changes](replace/README.md) through 5521 genuine deletions strictly lose sites. Arbitrary sizes work under additional assumptions, including [nearby orientations](replace/match/README.md) or [a hyperplane reflection](replace/mirror/README.md). Arbitrary sizes with arbitrary reinsertions would settle the main question.
* [A common window test](replace/windows/README.md) allows different models in different balls. The [Voronoi cell argument](replace/tiles/README.md) also gives an optimal packing theorem for rounded bodies. Neither supplies the missing geometric information in an arbitrary ball of a dense sphere packing.

## Where I would spend the next effort

The [signed cardinal energy](defect/cardinal/phase/README.md) provides one sufficient sign condition stated directly for arbitrary finite separated sets. It is proved near 256 translations of one lattice. It is unclear whether it holds generally. Look for an obstruction first, since even two full copies at arbitrary relative orientations would have to satisfy demanding inequalities. In parallel explore the equivalent unrestricted finite replacement problem, especially how a positive allocation could survive large changes of orientation. An alternative is to get an average volume loss paid by locations far from every equality model. The failure of the simple three-point witness at four points leaves room for stronger correlation methods.

Work was solo with local commits. No formal proof is claimed.
