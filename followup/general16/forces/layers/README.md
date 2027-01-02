# Can contact pressure ignore most sites?

[Seven-page proof](layers.pdf) · [LaTeX](layers.tex) · [Plan](plan.md) · [Example check](check.py) · [Log](check.log)

**Every dimension, no period or distance-spectrum hypothesis.** Consider any packing attaining the true supremal density. Its translation hull consists of its translates and all their local limits. In this hull there are stationary networks of forces on actual contacts, with the following properties.

* Each network occurs in an ambient packing of uniform optimal density. Its sites carrying pressure form a connected set of positive density in their own affine span. The law of this set, the forces and the ambient packing is ergodic under translations in that span.
* Choose a typical site of this set in the ordinary sense of spatial averaging. Weighting it by the total force there gives the law of a stationary walk, stepping along contacts with probabilities proportional to their forces. The total force has finite mean, with additional integrability in (4.2). The spatial law is recovered from the walk.
* In dimension sixteen at most 136 such pressure tensors suffice to give the isotropic tensor by convex combination. The examples can all be taken within the same minimal translation-invariant compact family. Any open patch condition seen by one occurs at bounded distances throughout the family.

There is **no claim of positive density in all sixteen dimensions** for the sites carrying pressure. A line of contacts might suffice for one direction. The different pressures need not live on the same packing. There is no new upper bound here.

## Review

1. In Lemma 3 local displacement tests on a compact family can be combined with a change of strain. Strict positivity at all contacts allows actual compression. There is no requirement that the altered packing be in the family.
2. Lemma 6 estimates expected occupation before a walk exits a ball. A single time step need not see all dimensions at any site. For the check on page seven, run `python3 -ISB check.py | diff -u check.log -` with standard Python and assertions enabled. It verifies the periodic example with all one-step determinants zero and all two-step determinants positive.
3. For Theorem 5 check the direction of absolute continuity in (4.5). The spatial average must include the marks, since edges can appear in the limit. The site measure from translation of the marked packing can have extra samples. Conditioning and rescaling recovers the exact force law.
4. The example check verifies no analytic arguments. This is a research draft for independent review. See also the [earlier periodic results](../README.md) and [selection using two lengths](../../fock/selection/springs/README.md).
