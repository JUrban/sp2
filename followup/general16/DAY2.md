# Two days on general sphere packing in dimension sixteen

December 28–30, 2026 · Solo research from `28063b2` on `research/solo16` · [Short report](DAY2.pdf) · [First checkpoint](DAY1.md) · [Index](README.md) · [Notebook](NOTEBOOK.md) · [Open questions](QUESTIONS.md)

**General optimality remains open.** With unit balls the target density
is $\pi^8/(16\cdot8!)=0.01470816439743\ldots$. The new [unrestricted
upper bound](tier/README.md) is $0.022423511124468$, or about 1.52456
times the target. It improves $0.022428351631302$ by about 0.0216%.
A denser nonlattice packing remains possible. The earlier [lattice
paper](../solo16/single/README.md) concerns lattices and predates these
two days. The claims here are research drafts with internal checks.
Independent review of the mathematical reductions is needed.

## The most useful new argument

[What density forces on the first ring of neighbors](response/response.pdf)
· [Guide, tables and reproduction](response/README.md)

For squared distance $4+2x$, $0\le x\le1$, put
$p=(1-x)^4$ and $q=(1-x)(1-1.06x+0.64x^2-0.36x^3)$.
Set both to zero elsewhere. Per center take the mean $H$ of
$\sum_j p_{ij}$ and $T$ of $\sum_{j,k}p_{ij}q_{ik}q_{jk}$.
Use any joint limit on growing balls of density $r$ times Barnes–Wall.
Each triangle is ordered and each neighbor can have fractional weight.

| Observable | Barnes–Wall | Forced by density $r\ge1$ alone |
|---|---:|---:|
| Weighted neighbors $H$ | 4320 | $>4064.11+5497.85(r-1)$ |
| Weighted ordered triangles $T$ | 1,209,600 | $>1179642.5+3138305(r-1)$ |
| Mean shared weight $T/H$ | 280 | $>275.191$ |

The second bound exceeds 97.52% of the Barnes–Wall count. There is
also a deletion procedure giving large finite induced subsets with
many weighted triangles at every site. None of these estimates forces
exact contacts or integral inner products.

* **If $T\le280H$**, even without a rule on the longer distances,
  $r<1.011949$. At or above the target this forces
  $4261.84<H<4349.061$. The [indicator version](response/near/README.md)
  forces more than 2576 ordinary neighbors per site on average at
  squared distances strictly below 4.1.
* If also every squared distance is in
  $[4,10]\cup[12,14]\cup[16,18]\cup\cdots$, then $r\le1$ by the
  [motion paper](angular/soft/incidence/score/link/motion.pdf).
  Neither condition is known to follow from density. Even bounding the
  mean by 517.4 would improve our unrestricted estimate.
* **A local shortcut fails.** One site in a packing of 8417 balls
  gives 298.27, increasing to 304.37 under equal splitting of the
  triangle weights. Any nonnegative rule using just the side lengths
  must put more than 84.69% of the weight of a triangle of squared
  sides $4,4,16/3$ onto the corner between its short legs.
  The [four-point relaxation](edge/barrier/contacts.md) already fails
  a necessary test for such an argument. An obstruction for a
  relaxation does not disprove the actual average inequality.

## The reader's dilation test

The [calculation of one-sided slopes](angular/soft/slopes/README.md)
confirms the concern. Multiplying squared lengths by $1+\epsilon$
makes the old positive charges grow at rate $69120$ per center while
the true tail from six on falls by about $4064.94$. The discrepancy
persists for arbitrary periodic first-order motions with nonnegative
contact strains. Keeping a negative term twice would be invalid.
The [signed comparison](angular/soft/signed/README.md) and
[local correction](angular/soft/incidence/score/README.md) retain
cancellations and recover the full first-order volume loss near
complete reference packings under the hypotheses of those papers.

The [new weights](angular/soft/incidence/score/link/README.md) handle
independent small motions of Barnes–Wall and two families that include
nonlattice examples. Write $B$ for total first-order stretch in contact
squares and $I$ for total inward crossing at six, with ordered sums.
The 72 shared contacts give $I\le(320/9)B$. For periodic first-order
motions with $B$ coming from nonnegative strains the derivative of
the **total** excess $N(T-280H)$ is $-576.8B+15.84I\le-13.6B$.
There are also a nonperiodic statement and a local theorem with explicit
tolerances. They require a comparison to a model.

## Other priority results for review

| Draft | Result | Main check |
|---|---|---|
| [Kissing bound](angular/record/README.md) | At most **6999** contacts, improving on the [7117 benchmark used here](angular/plan.md). The search and verifier build on Kravatskiy's work. | Two subdivisions of the integer certificate |
| [Three-point obstruction](uniqueness/cyclic/README.md) | The cyclic Euclidean three-point bound of Cohn, de Laat and Salmon, even untruncated, exceeds **1.032** times the target. This is a limit on a proof method. | Two checks of a nonrealizable witness |
| [Finite second moment](angular/finite/README.md) | Unique minimizers with explicit stability for $3\le d\le16$, $m\le2d$. | Stress and induction with a finite case split |
| [Near contacts](angular/soft/shell/README.md) and [common neighbors](angular/soft/wedge/joint/contacts.md) | At most 7031 through squared distance 4.002 and 7161 through 4.01. Any fixed pair shares at most 533 exact contacts. | Projected spherical certificates |
| [General density](tier/README.md) | Five short counts improve the unrestricted bound. A separate certificate gives disjoint volume greater than 10.4948018754402 per center inside radius $\sqrt3$. | [Clean replays](tier/replay/README.md) |

## What I would test next

Try to falsify the mean test on finite periodic examples and the
necessary [contact sphere inequality](edge/barrier/contacts.md) on large
kissing configurations. Any positive approach should explain the
difference between the single-site and averaged counts. Use
[the observed failure of compatibility between pairs and triangles](tier/triangle_profile.md)
to test constraints across two neighborhoods before expensive
certification. The numerical fit can redistribute its mass easily.
The new [priority file](QUESTIONS.md) keeps the unrestricted goal first.

## Reproduction

From this directory a first review can start with

~~~sh
(cd response && bash check.sh 6 && bash near/replay.sh 6)
(cd tier && bash verify.sh 6)
(cd angular/record && bash cover.sh 6999 6)
~~~

The linked guides list prerequisites, alternative checks and longer
replays. The 23 main response tables and six indicator tables were
regenerated exactly from their numerical searches. Neither solver
output nor figures from fitted multipliers are treated as proofs.
The first-day claims are described separately in [DAY1.md](DAY1.md).
All work in this interval was solo, with local Git commits and no
proof assistant.
