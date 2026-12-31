# Alternating distance bands at mixed denominators

**[Five-page paper](mixed.pdf)** · [Source](mixed.tex) · [Coordinate argument](plan.md) · [Run 57 checks](check.sh)

Suppose a packing in dimension sixteen has separation at least two. Write $d$ for each squared distance and assume

1. every $d$ is rational with reduced denominator **not divisible by four**, and
2. either $\sin(\pi d/2)\le0$ throughout or $\sin(\pi d/2)\ge0$ throughout.

Then upper uniform ball density is at most $\pi^8/(16\cdot8!)$, the Barnes–Wall density. If any $d$ is nonintegral, the density is at most $15999/16000$ of this value. This includes nonperiodic packings, sparse exceptional sites and varying denominators. An equality packing that is periodic has even squared distances. **The unrestricted problem remains open.** Both hypotheses matter to this proof.

## What to check first

* Lemma 2 in [the new draft](mixed.pdf) works in any dimension. On a $D_n$ block, count steps of length one to the positions of opposite coordinate parity. A position receives at most two steps, and two have to be opposite. A real test point either breaks runs or forces all the endpoint steps on a set of coordinates into a rare class. Above 90 percent of the occupancy maximum the resulting character must be trivial.
* Theorem 3 uses the [integral subset](../integer/integral.pdf). On a half grid at more than 97.5 percent of the target density, every point passing the same sign test against the subset lies on the eighth grid. Its sign can be different from the one inside the subset.
* Theorem 1 then uses the [large row](../row/row.pdf) and the [power of four](../even/square.pdf). An odd multiple of each point already lies in the lattice of the row. The eighth grid forces a power of two multiple into that same lattice, eliminating every exterior point by coprimality. The [half-integral theorem](../../../half/cover/README.md) and [integer theorem](../../../odd/integer/README.md) finish.
* Sections 4 and 5 use the [row recurrence theorem](../../../../distant/distant.pdf) to remove a common denominator assumption and to give versions testing only distant pairs. For tests in a cone the arithmetic condition is on the **limiting residues**. For all sufficiently distant pairs in all directions the restriction can be imposed on the actual distances.

## Reproduction

The final coordinate proof has no finite search. Earlier drafts in the argument use exact calculations. In this directory run

~~~sh
bash check.sh
~~~

This compares 57 outputs including the independent comparisons with their saved logs. Tested with Python 3.12.3, SymPy 1.14.0 for the second check, Bash and diff. Run in the source tree or the matching export with its directory structure preserved. A successful run checks arithmetic and reproducibility. The mathematical reductions in these drafts still need outside review.

The nearest case outside the denominator theorem has squared distances in $\frac14\mathbb Z$ with at least one odd numerator in quarter units. On that layer an odd numerator allows four consecutive choices among eight odd residues modulo sixteen. The mixed-difference identity used in the two-choice argument requires a new step.
