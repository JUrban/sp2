# Global bounds for the smooth interaction

**[Entire interactions with distant sign exceptions](smooth/README.md)** · [Fifteen-page proof](smooth/smooth.pdf). A sharp energy inequality on arbitrary nonnegative periodic measures. Beyond contact the sign is nonpositive except in a bounded number of balls of bounded radius which can be sent arbitrarily far away. The exact limiting cost explains why this still leaves ordinary optimality open. The uncorrected optimization problem converges to the true packing density.

**[A threshold for actual packings](hard/README.md)** · [Proof for infinite changes](hard/tails/README.md). A strict loss theorem at nonzero coefficients, with the sign of the global threshold still open.

**[Sharp bounds with a Fourier penalty](price/README.md)** for arbitrary nonnegative measures, [ground states](free/README.md) and an [exact reformulation by clipping](level/README.md) follow the estimates below.

[Seven-page draft](global.pdf) · [LaTeX](global.tex) · [Plan](plan.md) · [Rigorous checker](check.py) · [Inputs](small.txt) and [second input](large.txt) · [Log](check.log) and [finer log](strict.log)

Take the [cardinal function](../../cardinal.pdf) with $C(0)=1$ and integral 16. Use $c=45/128$ on the diagonal instead of one, keeping $C(y-x)$ for every interaction of distinct sites. In one cell of volume $V$ the sharp target for the energy of arbitrary nonnegative masses of total mass $M$ is $(45/8)M^2/V$. The inner sum includes all images in other cells. The [local theorem](../elastic/full/README.md) applies near every known periodic even optimum.

* **Without any separation** we get at least $(81/32)M^2/V$ and independently at least $(c/2)\sum b_x^2+M^2/(25V)$. The [binary counterexample](free/scans/README.md) disproves the sharp target in this unrestricted setting.
* **At separation two** the off-diagonal matrix divided by $c$ has spectral norm at most $1/2$, even in infinite volume. The earlier uniform bound on the row sums after this normalization was greater than one. This proves existence, uniqueness and locality of the positive optimizing weights on every packing.
* On page 3 we bound the total optimized weight above and below by the sums of two explicit functions of the individual row sums. These differ only in the coefficient of the squared row sum. Bounding the upper sum by $V/16$ would prove optimality. No such inequality is established here.

The certificate is made of two polynomials of degree nineteen with rational coefficients. A derivative of the Poisson kernel supplies the tail. The same step function controls the radial values on both sides of contact by the change of monotonicity of the exponential. The old cumulative distribution argument needs a continuation to do this.

## Reproduction

Use Python with python-flint and assertions enabled. Keep the two [parent](../audit.py) [files](../angles.py) one level up.

~~~sh
python3 -B check.py | diff -u check.log -
python3 -B check.py --strict | diff -u strict.log -
~~~

The two runs differ in precision, distribution mesh and truncation of the theta sums. The search used a real-valued linear program with margins introduced in both variables. Only the two integer lists enter the proof. In particular a first fit passed the raw samples and failed the interval check in the far Fourier range. The corrected lists pass the full half-line.
