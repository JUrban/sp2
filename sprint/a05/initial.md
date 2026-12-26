# Applying the improved edge-radius estimate in seven dimensions

For arbitrary packings of congruent balls I obtain the strict density upper bound **0.316355332002857**. This depends on the external seven-dimensional cropped-volume and Fourier certificate used in [the earlier bound](../../flags/direct7.md). Run `venv/bin/python -B sprint/a05/certify.py` from the project root with assertions enabled.

Use [the flag geometry](../../flags/README.md), [the radius and turn estimates](../a02/README.md) §§1–3, and [the seven-dimensional kernel](../../flags/direct7.md). In dimension seven set
$$
 b_0=5/3,\quad c_0=12/7,\quad a=7/4,\quad Q=37/21,\quad R=1.62,\quad
 H=1.804,\quad J=1.86.
$$
Use the second weight $w=31/100$ in the turn estimate. In particular $E=64(H-a)=3.456<4$ as needed for the compressed Gram estimate. The rational check gives 96 boxes verifying the turn bound, so every two-face has at most four short vertices. Use the linear price $G(d)=d/2$, multiplier $\mu=0.008$, and long-flag assignment $A=0.000665$. The same short and long interval tests apply verbatim with $n=7$ and $p=0.000340$. They pass in 15 short and 7 long intervals. The checker uses the direct kernel lower bound for $f$ throughout, with joint convexity verified through $J$. Every interpolation interval used lies at or below $J$, since the argument at each mesh triangle is strictly below the final squared radius $q\le J$ and $2000J$ is integral.

Thus the exterior fraction over the period is at least $p$. Apply the quadratic comparison in [the previous seven-dimensional proof](../../flags/direct7.md) with $h=(p-0.0002805474856)/1.01$. The resulting endpoint is strictly below the displayed number.
