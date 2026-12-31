# When one large arithmetic subset controls the entire packing

[Six-page proof for even squared distances](anchor.pdf) · [TeX](anchor.tex) · [Four-page proof for integer squared distances](large.pdf) · [TeX](large.tex) · [Plan](plan.md)

Consider two-separated centers in dimension sixteen. The squared distances satisfy either of the following rules, with the same choice throughout.

* Avoid $(4j,4j+2)$ for every integer $j$.
* Avoid $(4j+2,4j+4)$ for every integer $j$.

Then either of the following hypotheses implies that **every squared distance is an integer** and that upper uniform ball density is at most $\pi^8/(16\cdot8!)$.

* Some subset with even squared distances has upper uniform density at least $39/40$ of the target.
* Some subset with integer squared distances has upper uniform density at least $159/160$ of the target.

The thresholds use the absolute Barnes–Wall density. The subset can achieve its density in a different sequence of balls from the larger packing. The rest of the centers can have arbitrary real coordinates a priori. We still need a mechanism forcing a large enough subset. The unrestricted packing problem and even the two interval rules alone remain open.

## Stronger statements used in the proofs

* With an even subset as above, collect all real points whose squared distances to the subset obey one of the two rules. Each point can make its own choice. Even with **no assumption on the distances between these extra points**, they have integer squared distances to one another. On a unimodular lattice the key is to test the character of twice a displacement first, and then the sum of two characters.
* Within an integer subset obeying the rule at or above the indicated threshold, assign weight $4/3$ to a site involved in any odd squared distance in the subset and one to all other sites. The weighted density still obeys the sharp upper bound. This extends the $1023/1024$ range in the [integer bound](../odd/integer/README.md).

## Checking the calculations

Use standard Python with assertions enabled in this directory.

~~~sh
python -ISB anchor.py | diff -u anchor.log -
python -ISB large.py | diff -u large.log -
~~~

The first verifies the moment, root, determinant and vacancy estimates. The second runs the determinant comparison and checks the binary incidence estimates. They do not verify the proofs. These drafts use the earlier [integer](../odd/integer/README.md), [binary grid](../odd/layers/slice/README.md) and [mixed determinant](../mixed/README.md) arguments, and need independent review.
## Correction, December 31 at 17:06 UTC

The first draft on page 4 overlooked one coset of the dual of $D_{16}$. The half-integer coset outside $D_{16}^+$ can have **even** squared norm. If restricting to $D_{16}$ halves the order $s$, then $s$ is even, and in the case needing this argument $sy$ has half-integer coordinates of this kind. The earlier coordinate bound $a<2$ gives $2> a\ge 8/s$, hence $s\ge6$. The restricted order is therefore at least three, sufficient for the count. At $s=2$ only full order can occur. The statement and constants are unchanged.
