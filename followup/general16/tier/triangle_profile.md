# What the sampled multipliers say about common neighbors

[Script](triangle_profile.py) · [Output](triangle_profile.log) · [Proof and definitions](../response/response.pdf)

These are numerical diagnostics for the two saved optimizations. They
are neither configurations nor rigorous dual certificates. Run
`python triangle_profile.py` here. For a row $(a,b,c)$ of the short triangle
chart the three squared sides are $4+4(T-1)(1-t)$ at $t=a,ab,abc$.
Multiply its saved multiplier by $65535\cdot100/(a^2b)^h$ to undo the
objective normalization and the scale of the cyclic inequality in the
[search](../../solo16/universal/search/weightcap.py). Count each base
twice for its two orders. The pair masses use the normalization from
[profile.py](profile.py).

| Sample | Base mass $H$ | Exact contact mass | Mean restricted to all-contact triangles and bases | Original mean | Smaller leg weight |
|---|---:|---:|---:|---:|---:|
| Previous upper bound | 7312.43 | 7258.71 | 532.60 | 534.2915 | 534.2804 |
| Five short counts | 7313.31 | 7031.00 | 496.97 | 534.8977 | 534.8319 |

In the last entry, triples of contacts account for 477.782. Allowing
squared sides through 4.01 adds 42.647. Those with maximum squared
side from 4.01 through 4.1 add another 12.930. Thus the relevant part
of the distribution is very near contact. In particular a bound on
the mean restricted to all-contact bases and triangles can miss
substantial contributions.

There is an immediate inconsistency with the
[570 bound](../angular/soft/wedge/joint/discount.md). Restrict the base
to $[4.002,4.003)$ in squared distance and include only contributing
third sites with both squared legs below six. The sample has base mass
130 and pays about 318129, or **2447 per base**, using the squared ramp
with $H=0.4$ and $\lambda=0.78$. This is driven by an especially heavy
equilateral node. The exact contact mass also exceeds 6999. The
independent discretizations for bases and triangles make any such test
sensitive to a shift of the nodes. An exploratory refit with a price
for a single interval gained less than $3\cdot10^{-8}$ in predicted
density. The observation only separates these sampled multipliers.
A strong inequality should survive redistribution among nearby radii.
