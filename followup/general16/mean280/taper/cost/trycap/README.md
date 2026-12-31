# Reoptimization with the wider cap

[Geometric theorem](../../joint.md) · [Candidate terms](mix.py) · [Predictions](impact.log)

This is a numerical comparison using the unweighted
[contact search](../../../../angular/search/README.md) and the
[width 0.2 search](../../total/search/README.md).
The wider cap is valid on both. For normalized inner products
$t,u,v$ let $L=(p^2+q^2)/2+pqt$. The 497 additional directions
use the charge
$$
 J(t;u,v)=\frac12\left(((pu+qv)_+)^2-\frac{13}{14}L\right)_+
    +\frac12\left(((qu+pv)_+)^2-\frac{13}{14}L\right)_+
$$
at allowance $15 L/7$. Prices are nonnegative piecewise linear
functions of $t$. Both endpoints are omitted from the charge.
These choices have index 15 in the patches. Each trial starts from
the same input as its control. We used 38 updates at a trial size
of 6950 for the contact problem and 7020 for the taper.

| Target | Control | With wider cap | Difference |
|:---|---:|---:|---:|
| Contacts | [6998.98](contact-base.log) | [6998.59](contact-a.log) | −0.40 |
| Taper | [7044.48](taper-base.log) | [7041.73](taper-a.log) | −2.75 |

The comparison uses a secant estimate of a zero, with the angle
multipliers from the last local linearization held fixed. The
[diagnostic](impact.py) evaluates the same weighted residual at
the trial size and at a size larger by 51. The new price variables
are used in both searches but the estimated gain is quite small.
The residual peaks in the logs need not have converged. These are
neither proof inputs nor estimates of what an actual packing can do.

Run `bash replay.sh` in this directory. The script makes and keeps
a temporary directory. It uses the prerequisites of the original
two searches. For a one-step test of each of the four runs use
`COUNT=1 SINGLE=1 bash replay.sh`.
