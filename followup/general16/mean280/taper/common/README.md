# A cap of 45 degrees

**[Seven-page proof](cap.pdf)** · [Source](cap.tex) · [Earlier weighted projection theorem](../direction.pdf)

For a direction $e$ and unit vectors $u_i$ set $\Phi_e(u_i)=(2(e\cdot u_i)_+^2-1)_+$.
There are two different sharp results.

* If the products of distinct unit vectors are at most $(1+\delta)/2$,
  then the sum of $\Phi_e$ is at most $1+(d-1)\delta$ in dimension $d\ge8$
  up to and including $\delta=1/(d-1)$. This interval is maximal.
  At the upper endpoint there are two equality cases, with $d$ and
  $2(d-1)$ positive terms. Applied to directions in a packing about
  a site, through squared radius $4+x$, the result is sharp for
  $0\le x\le4/(d-2)$. In dimension sixteen the transition occurs at
  squared radius $30/7$.
* For a radial weight $w(x)$ at squared radius $4+x$, if the weighted
  sum can never exceed one and $w(0)=1$, then necessarily
  $w(x)\le(1-(d-1)x/4)_+$ at every $x\ge0$. This uses just $d$ sites
  around a center. The earlier theorem proves sufficiency for $d\ge8$.
  Thus even discontinuous choices cannot improve on the linear taper
  while preserving the normalization and allowance.

The first result uses a scalar inequality proved with rational arithmetic.
The whole calculation is specified in the paper. The second uses no
numerical checks.

~~~sh
set -eo pipefail
python3 -ISB check.py | diff -u check.log -
python3 -B other.py | diff -u other.log -
~~~

The main verification needs just Python. Keep assertions enabled.
The second check uses python-flint and the unsimplified expression.
It uses wider intervals than needed in both rows and a different
subdivision.

These results concern concentration around one direction. For a limitation
on summing directional tests see the [all-degree examples](../../../angular/atoms/README.md).
