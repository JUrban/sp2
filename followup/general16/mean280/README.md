# Touching pairs and the mean of shared neighbors

n[Nested cliques and two marked points](clique/README.md) · Exploratory test
**[Three weighted kissing bounds](taper/total/README.md)** for any packing site, including a taper through squared distance 4.2 with total below 7070.

[Seven-page paper](mean280.pdf) · [LaTeX](mean280.tex) · [Contact sphere](sphere.md) · [Mixed radii](mixed/README.md) · [Unrestricted contact sphere](link/README.md) · [Plan](plan.md)
[Sharp directional bound in every dimension from eight](taper/direction.pdf) · [Proof and equality cases](taper/rank.md)


[Bounds with decreasing weights](taper/README.md) · [Projection through squared distance 13/3](taper/chain/boost.md)

[Six-page mean-degree draft](degrees.pdf) · [LaTeX](degrees.tex) · [Replay](degrees.sh) · [No distance gaps](marked/README.md) · [Two cutoffs](link/bands.md) · [Density comparison](marked/density/README.md)

The [weighted mean](../response/README.md) counts shared neighbors
per short edge. At Barnes–Wall it is 280. A bound by 280 on average
would reduce the unrestricted upper bound to below 1.011949 times
Barnes–Wall. A further step would still be needed for general
optimality. The [motion criterion](../angular/soft/incidence/score/link/README.md)
closes this last step under a rule on the longer distances.

* Theorem 1 gives a mean touching degree at most
  $280-7(4320-n)/216$ on a contact sphere of size $n$ whose squared
  chords avoid $(6,8)$ and $(10,12)$. It does not need antipodality.
* Theorem 2 gives an upper bound on the weighted excess for **all**
  packings by a signed sum of counts of common neighbors. Only chords
  in the two intervals can contribute positively. When no pair in those
  intervals shares a neighbor at squared distances below six, the
  weighted mean is at most 280. A simple unconditional sign argument
  is still missing.
* Theorem 5 gives a second bound by four statistics per pair and
  the two-point distribution. It keeps the cost of stretching the
  two legs. Theorem 7 shows this recovers the exact first derivative
  of the excess at Barnes–Wall and other complete stars. It covers
  arbitrary periodic motions and both directions of motion at the
  second shell. On changing squared distances by a factor $1+\eta$,
  the initial rate per ordered contact is $-2307.2$ for the excess
  and this bound. The uncorrected long sum gives $+1260$.

## Replay

From this directory run `bash check.sh`. The first calculation in
each pair uses python-flint and NumPy. The second uses just the
Python standard library. The two checkers share the input data and
the meaning of each entry. They use different polynomial
representations, positive-definiteness tests and subdivision rules.
They use [the neighboring verifier directory](../response/README.md).
The [second interpolation run](mixed/tangent.log) includes the
first, and checks the first-order arithmetic.

[Direct short and long credits](mixed/credit.py) · [Log](mixed/credit.log) ·
[Interpolation check](mixed/tangent.py) · [Log](mixed/tangent.log)

Internal checks are complete. Independent review remains desirable.
