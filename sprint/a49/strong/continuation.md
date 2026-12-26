# Audit of the tighter all-dimensional corrections

I found **no gap** in the [continuation verifier](../../lead/continuation/intervals.py)
or [table](../../lead/continuation/coefficients.csv) at `1b7cbff`.
This updates the [previous audit](README.md) to the triple
$2.837,2.8596,2.8991$. The underlying [analytic graph estimate](../../a57/strong/proof.md)
and [its implementation](../../a57/strong/enclose.py) are unchanged.

The independent [table check](continuation.py) uses the written
decimal upper coefficients and the [integer interval arithmetic](../graph/intervals.py)
of my earlier graph audit. Every interval starts at the successor of
the previous right endpoint. All 2,356 intervals are nonempty and
they cover exactly the 99,934,463 integers from 65,537 through
99,999,999. All thirteen profiles occur. The additive correction
$t\log n/n^{1/3}$ decreases on this range for $t>0$ since its
derivative has the sign of $1-\log(n)/3$.

| $t$ | Target | Worst interval in the table | Trial | Lower bound on coefficient slack |
|---:|---:|---:|---:|---:|
| $0$ | 2.837 | 3,115,000–3,115,342 | 10 | .0000183195 |
| $1/8$ | 2.8596 | 327,282–327,854 | 2 | .0000060923 |
| $1/3$ | 2.8991 | 293,000–293,108 | 12 | .0001011859 |

The old profile lengths and perturbation flags are unnecessary.
The graph proof permits arbitrary positive lengths with the stated
support and norm checks. In particular the perturbation is allowed
even on trial zero at the first dimension. On the new discrete
profiles the argument of the eighth-degree polynomial would often
be out of range. As discussed in the previous audit, the verifier
uses the exact square root for that factor on the discrete row.

For a separate check of the upper coefficients I used a57's
`score` with 260-bit working precision, a new parser for the written
decimal parameters and a split at the integer midpoint of each
block. The extra profiles have their own $L_0$. The ten original
profiles use $8.32$ through index four and $8.29$ thereafter.
I formed the last-row trial parameters with 90-digit decimals and
chose each half-interval's final row parameter to preserve the
original $\alpha$ up to that decimal rounding. The chosen values
are themselves valid trial data. No equality with floating-point
proposal values is used. Each half must pass the full support and
score checks with its original CSV ceiling. This tests the dependence
on the changing last row and the implementation of the profile
selection. It shares the analytic bound evaluator with the original
replay.

The [independent bridge](bridge.log) already gives upper coefficients
below $2.802494,2.836944,2.894361$ respectively on dimensions
3,000 through 65,536, by using only the primary vectors from a35.
For smaller dimensions the previous early stopping rule used looser
targets, so the script reruns those integer tests at the tighter
limits. It also reruns the checks above 100 million with the
conservative scaled profile table and both a55 handoffs from the
previous audit. The odd-dimensional estimate still applies since
the smallest target exceeds $1+1/3$.

To replay from the repository root with assertions enabled and
python-flint, run

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 3 venv/bin/python -B sprint/a49/strong/continuation.py
~~~

The [run](continuation.log) passed. Every one of the 4,712
subintervals lay below its CSV coefficient. The closest difference
in that check was approximately $8.97\cdot10^{-7}$ at 292,999.
With early stopping at the first successful trial, the small
dimension check gave its closest coefficient at 1,331, about
$2.89909576$ for $t=1/3$. The upstream small-dimension verifier
can use a stronger trial there. Neither check relies on the rounded
values printed in the log.
