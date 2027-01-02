# Can extra frequencies give a four-point obstruction?

[Six-page proof](modes.pdf) · [TeX](modes.tex) · [Exact check](audit.py) · [Output](audit.log) · [Plan](plan.md)

Use minimum distance $\sqrt3$ on $G=B^*$ where $B$ is Barnes–Wall at minimum two. These are the units **before** dilating the [six-point example](../../README.md). Only the first shell of $G$ is forbidden. We relax the periods of that construction to see if the extra variables could defeat positivity of arbitrary squares of pair counts.

| Test | Periods $B$ | Periods $2G$, divided by 256 |
|---|---:|---:|
| Actual maximum | 9 | 9 |
| Strong four-point maximum | $(7+\sqrt{145})/2$ | $(7+\sqrt{145})/2$ |
| Needed for the Barnes–Wall density | $65536/6561$ | $65536/6561$ |
| Feasible with marks through six | 10 | at least 10 |

The larger graph has **65,536 vertices**. Its largest independent sets have **2,304** vertices and are precisely the lifts from the smaller graph. Even the formal four-point optimizers all come from the smaller graph. Theorem 1 gives a spectral inequality for arbitrary periods or none. An improved four-point example on this grid would require mass on extra frequencies where $W< -1/14$ in the notation of page one. The last paragraph of the paper gives a frequency with $W=-3$ already for periods $2B$. This test leaves both that case and the unrestricted four-point problem open.

* Take the means of the occupations in the original 256 classes. The excess of the mean even-pair mass has an exact price on frequencies outside $G/B$. For actual data the weighted clique bound suffices. For arbitrary moments use the [two binary squares](../README.md) with the correction for non-idempotent means.
* For the larger graph the eigenvalues on all additional characters have the favorable sign. The only tools needed are the moments through degree six of the first shell and the traces of the adjacency matrix and its square.
* Run `python3 -B audit.py` with SymPy and assertions. This checks the scalar algebra and constructs the entire spectrum separately by an integer Walsh transform. It does not check the analytic passage to invariant means. This is a draft for mathematical review.
