# The whole first annulus costs less than 8319

**[Proof and verification details](proof.md)** · [Plan](plan.md) · [Matrix entries](blocks.txt)

For any site of a packing in dimension sixteen with separation at least two, sum the **positive part** of the [contact kernel](../../../defect/interpolate/full/even/quad/reverse/README.md) at any coefficient $c\ge24576/5$ over every other site through squared distance six. The sum is **strictly below 8319**. It is still below 8319 if the contribution at squared distance $s$ is increased by a factor $8319/(8319-75(s-4))$. There is also a rational weight version. All the mixtures of radii are covered by the same certificate.

An ordinary spherical linear programming argument with matrix-valued radial weights suffices. For comparison, the same method on the contact sphere alone cannot give 8313.78083 or less. This is a result on the approach suggested by the reader. The [6999 bound](../../record/README.md) for contacts and [7244 bound](../grouped/README.md) through 4.024 at $c=5320$ use stronger angular information. The actual density still needs an estimate for the signed tail.

## Checking

Use Python 3.10+ with NumPy and python-flint. Keep the directory layout including [the seed formulas](../../../defect/interpolate/full/even/quad/reverse/pay/prices.py). No optimizer participates.

~~~sh
set -eo pipefail
for f in check other match scale laplace; do
    python -B "$f.py" | diff -u "$f.log" -
done
python -B laplace.py theta | diff -u theta.log -
~~~

* [Polynomial expansion](check.py) · [Log](check.log) · [Independent expansion and subdivision](other.py) · [Log](other.log) · [Comparison](match.py) · [Log](match.log). Every one of the 4070 initial rounded ordinates agreed. The two covers use different precisions and split rules.
* [The modular comparison](laplace.py) uses ball arithmetic, followed by a univariate polynomial in exact rational arithmetic. It passes with [real series](laplace.log) and [complex theta evaluation](theta.log) on different meshes.
* [Calibration on the contact sphere](scale.py) · [Log](scale.log). A short rational check valid for every harmonic degree. This is a limitation on the elementary method used here.
