# Compatibility of large opposite caps

[Proof](cluster.pdf) · [LaTeX](cluster.tex) · [Arithmetic](check.py) · [Run](check.log)

Take the contacts $S$ at a single site, in separation-two units. Assume only that the squared distances below 11.58 between contacts are in $\{4,6,8,10\}$. For a contact $v$ and $k$ distinct other contacts,
$$
\sum_i -v\cdot x_i\le 4\sqrt{k(k+1)/2}.
$$
Over all $9\le k\le16$ together, at most **16** directions can attain this bound. They are linearly independent. At most **20** can attain it to within $10^{-10}$ in the sum.

The first assertion has a short proof by algebraic integers. The second uses small finite tests. Run `python -B check.py` with assertions enabled in this directory. The script uses the Python standard library. The printed counts include symmetric repetitions.

The [sampled relaxation](../link/README.md) suggested testing simultaneous extreme groups near $k=14$. Approximate numerical averages over pairs do not imply that individual directions attain the stated thresholds. There is no density or unconditional kissing bound here.
