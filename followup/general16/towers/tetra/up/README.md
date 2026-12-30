# Fifty-one directed steps

**[Four-page packing theorem](up.pdf)** · **[Four-page orthant theorem](orthant.pdf)** · [Initial plan](plan.md) · [Angular notes](orthant.md)

## A test on one nonempty subset of a 16D packing

At each marked center use **sixteen forward and thirty-five descending contacts**, with the chosen neighbors in the marked set. The test on the first page of [the paper](up.pdf) uses angles, including between successive steps. It allows arbitrary other centers, and gives the sharp upper density $\pi^8/(16\cdot8!)$ even with a sufficiently small positive error. The tolerance is existential. The marked set can consist of half the sites at equality. Having 51 contacts alone gives no such conclusion.

At zero error the sixteen forward directions are an orthogonal basis. Nonnegative cross products at adjacent lists force identical oriented axes. The other contacts project into an orthant, where a spherical estimate recognizes a Steiner triple system. We get a binary code from forward translations even without having the reverse ones. Each descending step can now be repeated, giving a path of length five for every reverse axial step. A component fills an entire extended perfect code lift. All additional centers must occupy half-odd sites. The positive tolerance uses [the earlier local counting theorem](../../../replace/windows/README.md).

## A spherical packing result in its own right

The maximum number of **unit vectors in one orthant** with mutual inner products at most $1/3$ is **26 in dimension thirteen and 35 in dimension fifteen**. No integrality assumption. The latter is the first nontrivial case with odd parameter in the second family of [Theorem 1](orthant.pdf). That family also gives exact counts 15, 63, 255, 1023 and so on in dimensions 6, 28, 120, 496 and so on, with maximum inner products $1/2,1/4,1/8,1/16,\ldots$ respectively.

For the proof use a trace bound and classify the column supports at spectral equality. The binary design constructions in the second family use the classical dual of a hyperoval. See [Gezek, Mathon and Tonchev](https://arxiv.org/abs/2001.11431) for background. There is no priority claim for the trace bound or constructions. The orthant condition is essential to the column argument. The extra conditions for rigidity at 35 are in Theorem 3. It remains open here whether they can be dropped.

## Checks

From this directory use Bash and Python 3.10+ without disabling assertions. All three scripts need only the standard library.

~~~sh
set -eo pipefail
for f in orthant steps; do python -ISB "$f.py" | diff -u "$f.log" -; done
(cd ../../../replace/windows && python -ISB check.py | diff -u check.log -)
~~~

The [spherical checks](orthant.py) test the parameter formulas and rounding inequalities and construct the two triple systems and four hyperoval designs directly. The [directed checks](steps.py) test every vertex of a linear and a nonlinear extended perfect code, the reverse paths, and the layer counts from the zero word. The mathematical arguments still need independent review.

Both the explicit axis tests and the existence of the marked set are substantial restrictions. No claim is made that an arbitrary hypothetical counterexample must pass these tests.
