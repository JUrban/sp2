# Can an exact local proof exist?

[Ten-page proof](relative.pdf) · [TeX](relative.tex) · [Initial plan](plan.md) · [Arithmetic examples](check.py) · [What happens at isolated defects](finite/README.md) · [Interfaces with no periods](wall/README.md) · [Selection by finite changes](ground/README.md)

A January 1 reader memo asked for a canonical divergence on the space of packings. Theorem A there gives approximate local certificates using probability measures. To seek an exact certificate with a stability term, we remove the finite reference family of known even optima and allow infinite measures. This gives an exact alternative. **Neither side of the alternative is established unconditionally for the packing problem.**

Use unit balls in dimension sixteen. At a site let $D$ measure distance from the finite reference family in a sufficiently large, fixed window, with a choice of orientation. For a measure on rooted packings, require balance of mass sent and received whenever the root is moved to another site. Only the integrated mismatch has to be finite. For instance, count the different ways of rooting a single lattice with one site removed. This example has infinite mass.

[Theorem 2](relative.pdf#page=2) proves equivalence of the following.

1. For every such nonzero measure on nonreferences, the total square of the modular field error exceeds the signed pair sum of the [signed paper](../README.md). These integrals remain finite even if the total mass is infinite.
2. The excess is at least a common positive constant times the integrated mismatch.
3. One continuous local redistribution makes the volume assigned to each center at least sixteen plus a common positive constant times the mismatch there. The redistribution is regular at the references as defined on page one.

The positive answer would prove the conjecture for all packings, even in a stationary moment hierarchy at some finite level. No particular level is predicted. We use a covering bound of six in the alternative. Adding all feasible points of one shifted cubic grid enforces this bound also for local laws. The transfer proof then uses just one bounded window. The density conclusion has no covering restriction.

## A single walk

[Theorem 6](relative.pdf#page=7) is another equivalent condition. Once the initial geometric choices are made, use the same transition rule everywhere. It moves to a nearby site at rates proportional to a positive weight there. A bounded continuous score equals one near reference packings. At every rooted packing ask whether there exists a bounded stopping rule giving strictly positive expected accumulated score. The bound on the number of steps can depend on that individual packing. This condition is sufficient. Compactness then supplies one common time with positive expected sum everywhere, and equation (6.3) gives the finite transfer after truncation. If this fails, a single rooted packing defeats all bounded stopping rules simultaneously.

## Audit

* The model list, rigidity, stress and finite-radius near-reference estimate come from [the modular paper](../../../../solo16/modular.pdf) and [the signed proof](../signed.pdf). The use of these inputs does not assume the sign being sought.
* In Lemma 3 a periodic circulation can run across cells. Inversion through a site closes every such walk by a second, transformed copy. Extending whole closed walks eliminates the divergence issue at infinity. Integrating a difference of two nonintegrable functions separately could otherwise produce a spurious charge.
* Proposition 4 identifies that charge with a signed score independent of the volume weights. In Lemma 5, to show reversibility, keep the actual arrows in the entropy calculation even when distinct positions induce the same rooted configuration. The logarithm of the weight need not have finite mean.
* In Lemma 7, on a window containing at most $N$ sites, squares of degree $N$ suffice to force a probability law for the full window. This may require a very large moment order. The extension to the grid uses only bounded neighborhoods and is stationary after randomizing the shift.

Run `python3 -ISB check.py` with standard Python for small arithmetic checks, including the averaging identity and two calculations used in the next paper. These tests do not check the analytic arguments. The proof needs independent review. Two passes of pdfLaTeX rebuild each paper. The initial plan used a separation theorem. The final proof constructs the transfer from the walk itself.
