# December 30 to January 1 · Solo research plan

The target remains $\pi^8/(16\cdot8!)$ for unrestricted ball packings
in dimension sixteen. This run starts at `a55445c7` on December 30 at
20:23 UTC, with a checkpoint by December 31 at 20:23 and a further
day requested. Keep the [notebook](../NOTEBOOK.md) and
[priority file](../QUESTIONS.md) active. The [last report](../DAY2.md)
gives the baseline. Only local Git commits. Use at most 20 cores, 40 GB
RAM and 600 GB storage. No subagents or Lean.

## First questions

1. Does a spherical code of minimum angle 60 degrees in dimension 16
   have mean touching degree at most 280? This is necessary for many
   local proofs of the triangle mean. Seek real counterexamples, for
   instance in links of the sign block constructions and deformations.
   A degree-six polynomial appears to give the correct sign outside
   two open intervals. Understand equality and keep the signed error.
2. Does the [weighted triangle inequality](../response/README.md)
   survive mixed radii in that geometry? Fit a positive angular kernel
   varying with the two lengths. Test the tight triangle and diagonal
   conditions at the limiting points before committing to a large
   search. Retain the old weights where feasible so consequences
   transfer directly.
3. What can force the same inequality without the angular gaps?
   Inspect the costs at a joint neighborhood. The [four-point
   obstruction](../edge/barrier/contacts.md) already says bare linear
   tests will need additional input. A useful bulk threshold is 517.4.
   Test a new inequality by reoptimization before fitting certificates.
4. An average of 280 with no other hypothesis would still leave a
   1.195% gap. The stronger target needs either the signed long-range
   terms or a different method. In parallel consider local replacement
   and global consistency of shared neighborhoods. Test candidate
   statements on nonlattice equality examples and on independent
   first-order motions.

A distance restriction alone is not the final goal. Prefer an
unconditional improvement, a mechanism to remove a hypothesis, or a
sharp obstruction to a concrete next step. Keep separate accounts of
numerical evidence, proved reductions and exact checks.
