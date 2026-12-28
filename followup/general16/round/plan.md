# Can near contacts be rounded locally?

[Map of earlier results](../map.pdf) · [Open questions](../QUESTIONS.md)

## Objective for December 28–30

Prove the upper density $\pi^8/(16\cdot8!)$ without assumptions about periods, lattice labels or symmetry. Equivalently, rule out any periodic example of number density greater than $1/16$, with arbitrary period lattice and arbitrarily many sites. Record separately which statements use extra hypotheses. The first checkpoint is December 29 at 19:16 UTC.

## First tests

1. **Quantitative recognition.** For many neighbors at squared distance $4+O(\eta)$ and mutual products within $\eta$ of integers, when is the nearest integer matrix an actual integral Gram matrix in dimension at most sixteen? Seek a usable explicit threshold, then weaken the test by permitting missing neighbors, untested products, or some exceptional centers. Try small combinations, frame recovery, harmonic estimates and arithmetic of the rounded matrix. [Integral stars](../../solo16/stars/README.md) gives the exact geometry and [strain](../strain/README.md) gives a qualitative neighborhood statement.
2. **How to detect recognition from density.** Test against distortions of every equality family, sparse defects, interfaces between pieces and mixtures of large blocks. Exact contacts can disappear by arbitrarily small dilation. Even uniformly accurate local rounding need not make *long* distances close to even. The [removal theorem](../removal/README.md) needs information at large scales. A replacement needs either extension of the *rounded* geometry, or a density charge for failing to extend it. Try sums over actual triangles and force balance at periodic extrema. Keep the four-center and fixed-radius obstructions in view.
3. **Loss away from recognition.** To get the general theorem, pay for every unexplained center, including when a whole region is unexplained. A bound on a small defect fraction by itself can miss macroscopic mixtures with a denser example. Test any proposed implication against this operation before numerical work. A separate route is a density increment on a region in which nobody passes the local test.
4. **Calibration on the reflection class.** If detection fails, study what it would take on sparse binary codes. A subspace in the difference set is useful when it has comparable size and is efficiently packed. The [eight-site family](../reflectcode/limit/README.md) has maximum size four there even at the limit. The comparison must tolerate missing differences. Avoid further lists of special cases unless they test a mechanism that could work more generally.

## Review

Review the recent short-label count proof in parallel with these tests. For any proposed result distinguish examples, numerical evidence, exact finite checks and mathematical arguments. Preserve failed approaches and the reason each one failed.
