# An extra shell on the full eight-step cell

[Fourteen-page paper](eighth.pdf) · [LaTeX source](eighth.tex) · [Earlier fiber condition](../README.md) · [Local proof files](../blocks) · [Signed axis lemma](../../halves/axis/axis.pdf)

Use the Hamming grid $H$ modulo eight in each coordinate and squared minimum distance eight. This allows $2^{43}$ candidate sites. The bound without any further hypothesis is now **less than 1.022662 times** the target $2^{36}$. The bound is **sharp** subject to a local test described below. It uses no assumptions about the fibers modulo four. Neither sharpness without that test nor the general sphere packing theorem has been proved here.

* At each occupied site and in each of 32 signed coordinates take the neighbors with doubled entry there and squared distance eight or ten. Count these as $m$ inner, $n$ outer points. For a test with no Fourier calculations on the packing, sum $m+4n/65$ over all these slices. An average of at most 30 suffices. At equality in the packing bound all four-step translations and twice the affine words are periods and all squared distances are divisible by four.
* A slice can exceed 30 only for $9\le m\le24$ with two of those inner points at squared distance ten from one another. It suffices that at most one in 35 of the outer incidences be on slices of this kind. Excluding the associated triangles suffices in particular.
* [Theorem 2](eighth.pdf#page=2) and the [local calculations](../blocks) need no periodicity. The count $16m+n\le480$ holds if all inner products after projection are even, or if $m\le8$ or $m\ge25$. Odd products involving the outer points are always allowed.
* [Pages 3–5](eighth.pdf#page=3) give a Fourier test which is positive at all frequencies outside the smaller cell. It uses the two separate prices from the [previous proof](../columns.pdf) and a positive weight at squared distance ten. The new price is small enough to use the local count above. [Pages 12–14](eighth.pdf#page=12) give the projection and determinant proof for high inner counts.

## Reproduce the proof calculations

Run from this directory, in a checkout with the sibling directories or the review archive, using GCC with C++20, xz, and Python 3.10+ with NumPy. Keep assertions enabled.

~~~sh
bash replay.sh
AUDIT=1 SANITIZE=1 bash replay.sh
~~~

The second command includes the NumPy cross-check on all 2,097,265 price terms and runtime checks in C++. Each script compares against the committed logs. The signed axis search can take several minutes. No fitting software is needed. The price cross-check does not repeat the orbit enumeration, and neither replay constitutes independent review.

* [Walsh calculation](test.cc) · [Log](test.log) · [Direct character sums](direct.py) · [Log](direct.log)
* [Block computation](../blocks/blocks.cpp) · [Log](../blocks/check.log) · [Price cross-check](../blocks/audit.py)
* [Matrix bounds](../blocks/any.py) · [Shared matrix check and small case](../blocks/small.py) · [Projected caps](../blocks/caps.py)
