# Looking up a bound and reading the thresholds

Run this from the repository root with python-flint and assertions enabled.

~~~sh
python -B sprint/density.py 7 11 4096 65536 1000000 4000000000 20000000000000000
~~~

[density.py](density.py) prints a CSV with a strict upper bound on the occupied fraction and a path relative to this directory. The scope is integer dimensions $n\ge5$ except for 8 and 24. Up to 65,536 the answer is the exact decimal string from [results.csv](results.csv). Scientific notation has a separate exponent, which can be too large for machine floating point or a spreadsheet. In larger dimensions the script selects a rigorous upper estimate for $\log\Delta_n$, divides by $\log 10$ and rounds the mantissa upwards. It then verifies the claimed direction by comparing logarithms in Arb. This final rounding is conservative.

## Thresholds for exponential decay

For every pair $(r,N)$ in the table, every integer $n\ge N$ satisfies
$$
 \Delta_n<2^{-r n}.
$$

| $r$ | $N$ | $r$ | $N$ |
|---:|---:|---:|---:|
| .55 | 385 | .604 | 1,032,318 |
| .56 | 550 | .6041 | 1,588,172 |
| .57 | 865 | .6042 | 2,915,237 |
| .58 | 1,788 | .6043 | 8,195,000 |
| .59 | 4,150 | .60435 | 22,927,168 |
| .595 | 8,191 | .60438 | 88,677,152 |
| .599 | 19,834 | .60439 | 238,931,506 |
| .60 | 27,433 | .604395 | 622,480,077 |
| .601 | 40,686 | .60440055 | 4,000,000,000 |
| .602 | 69,257 | .604402 | 30,000,000,000 |
| .603 | 156,700 | .60440288 | 1,000,000,000,000,000 |

**Proof.** The [threshold script](rates.py) checks the highest applicable exponent in every row of the individual table from 385 onward. Put $\gamma=\log(2\pi/e)/2$. For the [compressed table](lead/continuation/) the condition on a fixed interval is
$$
 C<(\gamma-r\log 2)n^{2/3}.
$$
The right side increases, so it suffices to check the left endpoint and every change of target. From $10^8$ use any single [scaled profile](a57/uniform.md) that achieves the target. For a profile starting at $m$ the bound on the log density divided by $n$ has form
$$
 -R\log 2+C n^{-2/3}+\frac{B+D\log(n/m)}n .
$$
Here $C>0$ and $B>D\ge0$, so this is decreasing on $[m,\infty)$. This proves all entries through .604395, with thresholds for some further graph-only results also recorded in [the log](rates.log). The last three entries follow from the [disk calculation](a55/wide/disc/), the [variable contour](a55/wide/laplace/contour.md) at $n/10^8=300$ and the [earlier onset proof](lead/adaptive/threshold.md). Indeed $\gamma/\log 2> .60440054429$, so adding respectively $8.867\cdot10^{-9}$ and $1.474705\cdot10^{-6}$ gives strict inequalities as indicated. $\square$

The [shorter displacement](lead/adaptive/near.md) gives $.604402884$ from $10^{16}$ and $.604402888$ from $10^{18}$. Both the [Arb calculations](lead/adaptive/near.log) and [integer interval calculation](lead/adaptive/rate_check.log) give the last rate with a margin greater than $3.32\cdot10^{-13}$ at its starting point.

The thresholds are sufficient. We make no claim that any threshold is necessary. For example, the lookup code may select a stronger estimate from another proof, and a rounded output can cost a few units in the final digit. The theorem uses the original comparisons. The script also tests conversion at every change of row, and at sample very large dimensions.
