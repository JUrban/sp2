# An unrestricted upper bound from three weighted kissing inequalities

**[Seven-page proof](tapered.pdf)** · [Source](tapered.tex) · [Transfer argument](criterion.md) · [Weighted kissing inequalities](../mean280/taper/total/README.md) · [Previous bound](../tier/README.md)

**For every packing of equal balls in $\mathbb R^{16}$ the upper ball density is at most**

$$
\frac{4609219658636670308805105946}{206435604236101053770643090075}
 < 0.022327639050894.
$$

At minimum distance two, each center can also be assigned a measurable
region within distance $\sqrt 3$ of it, disjoint from all other
assigned regions and of volume greater than **10.5396277948267**.
In the same allocation, a center with no neighbor below squared
distance $4.2$ receives more than **12.37266**. The second statement
keeps the unused part of each weighted allowance in the argument.
Section 4 of the paper gives the formula at all intermediate counts.

The target is $\pi^8/(16\,8!)$, the density of Barnes–Wall. Our bound
is about 1.51804 times the target, an improvement of about 0.428%
over the previous general bound of this project. The general
optimality problem remains open. This is a computer-assisted proof
draft, pending outside review. The [January 2 comparison](../READER10.md)
locates a closer external benchmark of 0.0224267588047227. Our bound
is about 0.442% lower.

## Which inequalities are new?

Sum $(1-x/h)_+$ over the neighbors of a center, where $4+x$ is
squared distance from that center. Each sum has a strict upper
bound. All three are used at once.

| $h$ | Bound | Approximate price |
|---:|---:|---:|
| $1/8$ | 7040 | 2.032617 |
| $3/20$ | 7045 | 1.046764 |
| $1/5$ | 7070 | 2.602135 |

The [angular proof](../mean280/taper/total/tapers.pdf) uses a
[sharp projection bound](../mean280/taper/direction.pdf) and
the method of Alexey Kravatskiy. The weights vary continuously
when contacts stretch. They influence the diagonal and constant in
the [local density calculation](../../solo16/universal/criterion.md).
The exact prices are in [claim.json](claim.json), key `taper_counts`,
in units of $10^{-22}$. The long-edge argument uses the
[two-sided trace estimate](../flat/criterion.md). There is no
four-point overlap table in this certificate.

## Verification

* The three angular witnesses each pass two polynomial expansions
  and two subdivisions. See the [data and implementation
  details](../mean280/taper/total/README.md).
* The [interval proof](verify.log) and [integer proof](crosscheck.log) both give $0.022327709218572$ before radial comparison. The input
  SHA-256 is `b46855a212bd44518cfc622f96a9253d1d8bf502dc28d72da04f0eec2dc41608`.
* [Rational subdivision](checkrad.log) and [root isolation](cross.log)
  verify both the [density replacement](z.json) and the [finite
  replacement](finite.json). The latter gives a quotient below
  $0.022328172772326$ and allows the [volume argument](../volume/README.md).
  The [surplus calculation](surplus.py) checks the two largest
  relative shortfalls and the example allocations with rational arithmetic.
* All four stages passed in [clean archive reruns](replay/README.md). Implementations share mathematical
  assumptions, definitions and input data.

## Reproduction

Use Python 3.10+ with NumPy and python-flint, C11, C++20 with 128-bit
integers and OpenMP, and standard Linux tools. The interval path uses
little-endian IEEE binary64 with gradual underflow and correctly
rounded arithmetic including square root. See the [underlying verifier
notes](../../solo16/universal/README.md).

From the repository root, extract the pinned verifier if necessary
with `unzip -nq deliverables/replay-inputs.zip`. The standalone archive
already includes this dependency. Run from this directory with
assertions enabled.

~~~sh
bash verify.sh 8
~~~

The first argument selects the worker count. Optional second arguments
run just one stage.

| Stage | What it checks |
|:---|:---|
| angles | Two expansions and two subdivisions for each of the three angular domains |
| constants | Trace parameters, long-edge data and regression tests |
| local | Both implementations on the full domain, including the sorted triangle inequalities |
| radial | Both sign proofs for both replacements, finite multiplier and final quotients, allocation |

The full runs are substantial. A successful stage ends with its own
pass marker. To build the standalone copy from a local commit use

~~~sh
python -B ../overlap/bundle.py /tmp/d16-tapered.zip tapered
~~~

## Numerical context

The [sampled multipliers](profile.log) for the new fit are close
to the formal list in Corollary 2 of the weighted kissing paper.
There are about 7040 units of mass at contact, 30 at squared distance
4.125 and 75 at 4.15. About 1010 further units lie near 4.71. The
contact mass would still violate the separate kissing upper bound
of 6999. The [shape of the triangles](bases.md) changed. The [weighted triangle mean](../response/README.md) rose
from 534.83 to 545.73, even as the one restricted to contact edges
and contact triangles fell from 496.97 to 451.84. These numerical
masses need not be consistent between pairs and triples. They are
diagnostics of a sampled optimization. Run `python -IB profile.py`
to compare with the previous fit.

| Search | Sampled objective | Output |
|:---|---:|:---|
| Width $1/5$ alone | 0.022335704 | [V](fifth.log) |
| Width $3/20$ alone | 0.022331884 | [X](twentieths.log) |
| All three widths | 0.022327709 | [Y](fit.log) |

[repeat.sh](repeat.sh) rebuilds the optimizer with the [existing
patch](../tier/fit.patch). It needs additional solver dependencies.
The [final solve](repeat.log) reproduced the local certificate
byte for byte here, starting from [fit.npz](fit.npz). The optional
four-point price on this run was about $1.77$ times $10^{-14}$.
It was dropped on export. Both checkers use the resulting input
with that term absent.

~~~sh
bash repeat.sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B splice.py .
~~~

Use `ALL=1 TAG=Y bash repeat.sh` to do the longer calculation
from the older fit, substituting V or X for a single price.
The numerical search and fits can vary with the machine. Only the
three-width input was checked on the continuous domains.
