# Gaussian sums by sampling unit cubes

[Four-page proof](cubes.pdf) · [LaTeX source](cubes.tex) · [Initial plan](plan.md) · [Removing parity](parity.md)

At minimum separation two, take any subset of the union of the integer grid and its shift by $(1/2,\ldots,1/2)$ in dimension sixteen. Both even and odd coordinate sums are allowed in either part. At every grid site, occupied or otherwise, and every $t>0$, the sum of $e^{-t|x|^2}$ over displacements from that site is at most the Barnes–Wall sum. The same holds for positive mixtures. At a single Gaussian scale equality requires the full lifts of two extended perfect binary codes, one in each part, with the marked site included.

The binary inequality in Theorem 2 applies to every block length, any binary code of distance at least four, and any weight $b^k$ for Hamming weight $k$ with $0<b\le1$. It follows by splitting a product integral into edges and assigning each edge to at most one word. Independent couplings of the even and odd Gaussian samples then give a random unit cube. Its vertices inside the packing form just such a code. For positive mixtures with exponential tails there is a uniform deficit per incomplete cube, weighted by its distance.

This is an exact local comparison on a restricted grid. It does not settle the [positive autocorrelation problem](../spokes/drift/README.md). The specific kernel there has no assumed decomposition as a positive mixture of Gaussians.

No computation is needed in the proof. A supplementary check with Python 3.10+ and assertions enabled verifies the linear code enumerators, the paired coordinate model and one switched nonlinear code. It also checks the exact deficit under single-bit translations at fifteen biases.

~~~sh
python -ISB check.py | diff -u check.log -
~~~
