# Three cubic weights at the same kissing bounds

**[Four-page proof](cubic.pdf)** · [Source](cubic.tex) · [Derivation](argument.md) · [Data](correction.json) · [Earlier three-angle checks](../../mean280/taper/total/README.md)

In any packing of unit balls in sixteen dimensions, at each centre sum over neighbours at squared distance $4+x$. The sum of
$$
 (1-y)_+\left(1+\tfrac49 y-\tfrac1{63}y^2\right),\qquad y=x/h,
$$
is strictly below 7040 at $h=1/8$, 7045 at $3/20$ and 7070 at $1/5$. These improve the three [linear weights](../../mean280/taper/total/tapers.pdf) at every intermediate squared distance with the same upper bounds. Each of the original three-angle estimates leaves a positive square at each neighbour. The new comparison retains that square and estimates two functions of the product of two unit directions.

For instance if there are at least 6800 contacts then at most 7243 neighbours in all can lie at squared distance at most 4.1. This is a joint bound on the two counts. It does not improve the standalone bound of 6999 on contacts or prove the general density conjecture.

## Verification

Run the following here to check the correction to the angular proof. Both implementations pin the three old inputs by their uncompressed digests. Assertions must be enabled.

~~~sh
bash replay.sh
~~~

* [Check using Taylor polynomials](check.py) · [Output](check.log). Requires python-flint. Check both endpoints of the mass range and the whole interval by expansion.
* [Check using interpolation and Bernstein coefficients](other.py) · [Output](other.log). Uses only standard Python. The input matrices, feature and price definitions and the two mathematical tests are shared. The polynomial construction, sign tests and arithmetic implementations are separate.

With NumPy, SciPy, Clarabel and the [basis code](../../angular/record/kr/upper_bounds/), `FIT=1 bash replay.sh` also reruns the numerical [coefficient search](generate.py) from the earlier saved optimizations and checks byte agreement. These files are optional and solver results may depend on the machine.

Use the [original verifiers](../../mean280/taper/total/README.md) to check the underlying angular estimates separately. Both parts remain research drafts for independent review.
