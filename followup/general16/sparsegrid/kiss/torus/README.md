# A local density test with a price for missing periods

[Ten-page paper](price.pdf) · [LaTeX](price.tex) · [Exact check](replay.sh) · [Integer data](weights.json.xz) · [Log](check.log) · [Discovery notes](plan.md)

On the whole reciprocal grid of Barnes–Wall let $n_j$ count neighbors at squared distance $j$, let $h=4320-n_4$ and let $m$ count missing translates by twice a Barnes–Wall contact. For any periodic packing with center density $\rho$ one has
$$
  4320 C (16\rho-1)+\bar h + 0.00073\,\bar n_7+\bar m/6000
     \le 0.088\,\bar n_5 ,\qquad 1.172<C<1.173.
$$
All three counts on the left are nonnegative. Pairs are ordered. Page 1 gives the uniform bound on balls in nonperiodic packings. A mean contact deficit plus the seven term covering the five term suffices for the sharp density. Periodic equality under this condition forces all periods in $2B$, even squared distances and full contact counts. The unknown case on this grid has too many pairs at five relative to its deficits.

* [Pages 2–3](price.pdf#page=2) give the sharp contact count by hand, state the polynomial certificate and prove the density theorem.
* [Pages 4–6](price.pdf#page=4) describe the two exact Gram matrices of orders 40 and 29. They act by symmetric polynomials on the ball of 2,800,321 frequencies through squared norm five. The proof uses no floating-point estimate.
* [Pages 7–8](price.pdf#page=7) give a nonnegative local expression and a saturation theorem for every phase at once, assuming the contact condition after fixed finite averaging. In particular this covers all packings on the grid with no squared distance five. Together with the [first half of the eight-phase argument](../../../localize/phases/cover/rigid/edges/README.md), this gives another route to eight-phase stability.
* [Pages 9–10](price.pdf#page=9) allow every center in an arbitrary packing to snap a large fixed neighborhood, with positive tolerance, to a separately chosen grid meeting the local condition. This uses the [moving-grid argument](../../../localize/glue/moving/moving.pdf). The tolerances are existential. The hypothesis on the snapped patches is essential to the proof.

## Reproduction

Run the following inside this folder on 64-bit Linux with GCC supporting C++20 and OpenMP, and Python 3.10+ with its standard library.

~~~sh
bash replay.sh
~~~

The main verifier uses just [pairs.cpp](pairs.cpp), [verify.py](verify.py), the integer data and the log. It computes the orbits directly and checks total weights, positivity, signs and normalization by integer arithmetic. The decimals and digest are extra comparisons. In a checkout of the repository, this additional command enables the undefined behavior sanitizer and compares an earlier orbit generator with different words and cell counts, using [this small basis file](../../../localize/phases/cover/rigid/joint/basis).

~~~sh
CHECK=1 SECOND=1 bash replay.sh
~~~

Both passed locally. These are research drafts and code checks awaiting independent review. The basic absence-of-five density theorem was already proved [by local counting](../../halves/one/README.md). See also [the finite period theorem](../../torus.pdf) and [the sharp contact ceiling](../contacts.pdf).
