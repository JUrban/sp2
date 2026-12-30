# A finite test with room for error

**[Nine-page reduction](slack.pdf)** · [Source](slack.tex) · [Local plan](local-plan.md) · [Reason for the tolerance](test.md) · [Parent proof](../README.md)

Consider arbitrary unit balls in sixteen dimensions, with center set $P$. Fix a parameter $0<a\le a_*$ from the [positive smoothing theorem](../../README.md), for example $a=1$. Put $B=U_a*U_a/16$. This is a fixed, strictly positive, decreasing weight. It sums to one on the entire Barnes–Wall lattice and on every translation of any of the known periodic even equality patterns.

* **Theorem 1.** There exist a finite $T$ and a fixed $\delta>0$ such that if every occupied site $p$ satisfies
  $$\sum_{q\in P,\ |q-p|\le T} B(p-q)\le1+\delta,$$
  the upper ball density is at most $\pi^8/(16\cdot8!)$. Include $p$ itself in the sum. No hypothesis about the packing enters this test apart from separation. At equality a periodic packing passing the test must be one of the known periodic even patterns. The constants are existential. **There is no proof that every packing passes the test.**
* **Theorem 2.** On arbitrary packings the sum of the positive violations pays for the excess in density and a local loss in near-contact count and strain. There are also versions using a logarithm and powers down toward the reciprocal-volume criterion.
* **Theorem 3.** Choose any subset of the packing. Test it for 4319 near contacts in the subset at each of its sites with near-integral mutual products, or use the near-contact graph below. Mark failed sites and any site of the packing farther than three from this subset. The sum of $B$ at a packing center over the entire packing is at most one with an error exponentially small in the distance from that center to the marks. There is also a negative term for vacancies and strain. This works on finite patches, with no supplied labeling.
* **Corollary 10.** A second option only tests where the geometry fails. It allows averaging the excesses and losses of nearby sites in a finite neighborhood of such a failure.

## Proof dependencies

1. **[The contact graph](graph.pdf)** · [Source](graph.tex) · [Initial plan](plan.md). Take any integral kissing configuration of size 4320, optionally delete one neighbor, and record only the contacts including those to the central sphere. Every injective realization in dimension sixteen preserving the recorded lengths agrees up to isometry. This includes the configurations that cannot extend to any full packing. Existence of the graph is a strong hypothesis. The proof uses the [two types of stars](../../../../../../solo16/stars/stars.pdf). Its application uses [the subset theorem](../../../../../round/missing/missing.pdf).
2. **[The orientation-free comparison](drift.pdf)** · [Source](drift.tex). Assume a labeling over a whole reference including vacancies and a weak separation preventing collapse. Small errors in contact lengths alone now suffice for the [positive counts](../spokes.pdf) at each retained site. The estimates allow arbitrary rotation accumulated over distance. A simplex of seventeen inward labels pays for the exponential cost of a long displacement.
3. **[The reduction](slack.pdf)** uses only the exact completion part of the [missing-neighbor theorem](../../../../../round/missing/README.md). Insert nominal labels, identify the resulting charts on overlaps and lift their inverse map in a slightly smaller ball. Cut off the orientation-free proof and absorb the boundary terms by exponential decay. Finally a failed test gives a strict loss between two power means by [exact recognition](../../../README.md). A small fixed tolerance can be charged to this loss.

There are no new numerical hypotheses. The geometric and analytic steps are research proofs awaiting independent review. The earlier finite computations inform the inputs. From this directory use Python with assertions enabled to replay, including python-flint for the two monotonicity checks.

~~~sh
(cd .. && python -ISB lines.py | diff -u lines.log -)
(cd .. && python -B monotone.py --jobs 8)
(cd .. && python -B monotone.py --strict --jobs 8)
(cd ../../../../../round && python -B check.py && python -B missing/check.py)
(cd ../../../../../../solo16/stars && python -B check.py)
~~~
