# Arbitrary odd orders on the two grids

[Seven-page draft](roots.pdf) · [LaTeX](roots.tex) · [First checks](check.py) · [Independent arithmetic](independent.py)

Take any odd positive integer $q$ and either even unimodular lattice $U$ in dimension sixteen. Put centers in a translate of $U/\sqrt q$, two-separated. Impose one of the following rules throughout the packing.

* Allow squared distances $4$ and the intervals $[6,8],[10,12],[14,16],\ldots$.
* Allow squared distances in $[4,6],[8,10],[12,14],\ldots$.

The ball density is at most $\pi^8/(16\cdot8!)$. Each grid attains the bound. Above $4095/4096$ of this density all centers lie in one translate of an even unimodular lattice. This applies to upper uniform density with no assumption that the occupied part repeats. The earlier theorem for [thirds](../three/README.md) already handles $q=3$ and even removes the grid hypothesis in that case.

## How the denominator drops out

1. The imaginary part of a Fourier phase matrix now measures the cost $|\sin(\pi |x-y|^2/2)|$ of a pair. It can be tiny. But a large total cost to one exterior class forces the class to be correspondingly small by orthogonality modulo two. Use this in a compression of the matrix to two indicators.
2. [Two fixed prices](price.md) handle the middle of the range. Given one exterior site, assign the cost to the neighbors of each vacant lattice point. Opposite pairs and equilateral triples see two or three times the phase of the vacancy. A lower bound for a one-dimensional average works for every odd order at least five. Order three uses a lemma from [thirds](../three/thirds.pdf).
3. At higher densities a root with large projection modulo one on the exterior site forces short runs of occupied sites in steps of twice that root. Short runs have many unpaired ends. For few missing slots the first Fourier coefficient of the steps is therefore large, controlling the cost. The final [vacancy argument](vacancy.md) uses parity and the root moments to force a uniform gap from even a single exterior site.

The draft and all earlier research claims are subject to independent review. This is a restricted distance theorem. It does not settle general optimality.

## Verification

Run the following with standard Python and assertions enabled.

~~~sh
python -ISB check.py | diff -u check.log -
python -ISB independent.py | diff -u independent.log -
~~~

The second check uses a Lipschitz bound and a longer list of orders in place of the derivative jumps, cosine instead of sine for the evaluations, direct intervals in place of Bernstein coefficients, and the Dynkin tree for the parity counts. The first check includes all monomial types for the root moments. The calculations do not check the analytic and combinatorial arguments.
