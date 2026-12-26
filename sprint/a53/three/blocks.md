# Review of the independent block theorem

I found no gap in [blocks.md](../../lead/line/blocks.md),
[double.md](../../lead/line/double.md), or
[double.py](../../lead/line/double.py) at `f802bb2`.

## Pair and reduction checks

* In [the averaging argument](../../../geometry/line13/README.md)
  the estimate applies also in dimension thirteen. Every point
  of the second layer has squared distance at least $D>7/4$ to
  the first, so the scalar bound with hypothesis $6/5$ applies
  pointwise and on the closure by continuity. The coordinate
  projection of Haar measure has uniform subgroup distribution.
  Triviality means the corresponding unit vector belongs to the
  rotated dual lattice, whose half-integral coset has minimum
  square $13/4>1$. With no shared axis averaging gives $4D\le13/2$.
* Independent nearest choices in the differing integer grid sums
  are valid with arbitrarily small errors. One can flip a coordinate
  of the first frame even if it is in a differing block. When the
  two coordinate sums have matching parity, simultaneous translation
  on a shared axis makes them both even. The maximum $m$ before the
  flip belongs to $[0,1]$ by nearest-integer rounding in the first
  frame. The inequality $13m^2+4(1-m)>7$ excludes $m\le13/20$.
* On an exceptional block, comparison with $(2,2,2)/3$ and
  $(4,-2,-2)/3$ and their negatives yields the stated constraints.
  The latter translate has dot product $2z_1$ with $x$ and squared
  length $8/3$. With the mean nonnegative and $r\le1/3$, the
  largest sum of squared deviations is $2/3$, since the three
  deviations are bounded above by $1/3$ and sum to zero. This case
  saves $2/9>3(1-13/20)/5$. For $r>1/3$ the displayed deficit is
  correct and $m\ge\mu+r$.
* Four differing three-spaces use twelve axes. Each contributes
  at most $11/9-3(1-m)/5$ whether exceptional or ordinary, and
  $44/9+m^2+8(1-m)/5$ is below seven at both endpoints. Otherwise
  $c-3km/5\le 5(b+k)/6+2p/5\le2.9$. Thus
  $7-c-4+3k/5\ge3-(c-3km/5)\ge0$, giving
  $Q>(4-3k/5)m$. Hence $\sum t\ge Q/m$ pays the parity
  correction after exceptional savings.
* In replacing the odd frame out in a $4+1$ block, transferring
  the new fifth translation in that block to the other layer
  changes both parities by its old parity. A shared axis for
  the original pair suffices even if inside that block. Future
  steps can reapply the pair argument to the resulting packing.
* With four equal frames removed and common axes split off, the
  three-class contribution bound of 15 uses just circle cuts,
  so it works for linear costs. Two varying blocks therefore
  require two exceptional splits and three are already impossible.
  The single-block arguments are independent of this linear cost.

## Two exceptional blocks

* The maximum now only ranges over agreeing axes, a nonempty set.
  The weights $W_d$ decrease in $d$, so $W_a,W_b$ give at least
  the pointwise parity allowances with $d=3-c$. The loss of an
  agreeing triangle or pair on a distinguished edge is at least
  $p_b/2$, and the losses from different blocks add even for
  identical partitions. Total available loss is $2/3$.
* $p_d(t)/t^2$ decreases, and the monotonicity arguments giving
  $m>.895$ or $m>.8$ apply also at $m=1$. For $j\le1$ the charge
  conversion uses $Q-8C/3>4m$, since $8C/3=16/9$.
  On $[.8,.9]$ the checked right side decreases because $p$
  decreases and so does $(1-t)/t$. On the last segment $f(t)\ge t$,
  sufficient even though $f$ can exceed $t$ there.
  For $j=2$ substituting the specified $\beta$ gives exactly
  the two coefficients of the linear bound in the script. Its
  slab endpoints and interpolation include all relevant knots.
  On $[.98,1]$ one has $5/9+4(.98)-4>.7C$.
* In the cut test all distances and inequalities are affine on
  each simplex. The absence of a general bound $f(t)\le t$ is
  harmless because the script separately checks nonnegative loss,
  and $q_e\le1$ on cut edges. The positive part of the total
  edge error is at most the sum of its uncut costs, so the
  $3L/2$ bound gives $\sum R_e\le1$. On the union of the two
  triangles every shared edge retains the two separate block
  contributions in $d_e$. Each triangle has at most two edges
  crossing the other partition. Hence the final upper bound
  $4+1+8/9$ holds also for coincident or overlapping triangles.

Replayed with exact fractions and integer cut masks.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 15 venv/bin/python -B sprint/lead/line/double.py
~~~

Both tests passed, including 10,626 vertices and 160,000 simplices.
