# Twelve character bits

[Four-page draft](twelve.pdf) · [LaTeX](twelve.tex) · [Development notes for the next cases](plan.md)

For a two-separated packing in sixteen dimensions suppose $2d$ is integral and $\sin(\pi d/2)$ has one weak sign throughout, where $d$ ranges over squared distances. The polar rank is that of $4x\cdot y\bmod2$ on the difference lattice $M$ modulo $2M$.

**Theorem 1.** At polar rank at least twelve, upper uniform ball density is strictly below $127/128$ times $\pi^8/(16\cdot8!)$. At polar rank twelve with $\det(2M)$ a power of four, the factor is at most $16169/16384$. This closes the last rank at the upper end of the range in the [original reduction](../half.pdf). Together with the [four-site test](../faces/faces.pdf), the remaining ranks are six, eight and ten.

**Why the bound improves.** On an even unimodular lattice $L$ containing $4M$, form the group of characters $4x\cdot y\bmod4$, with $x$ on $L$ and $y$ in $M$. Its size is at least two to the power of the polar rank. Each independent parity condition defining a smaller coset costs a factor of $2/3$ in the mass bound from character counting. The factor improves to $3/5$ if the condition kills one of the characters modulo two. Apply this loss to sites that avoid the first few rejected groups in each of two successive selections.

**Verification.** Page four gives seven arithmetic steps including a worked example. Optional checks require only the Python standard library. The second program independently enumerates all padded nondecreasing multisets of prices for each of the two selections and compares the resulting upper bounds. Both methods give $16169/1024$ for the mass in units of 256 times number density.

~~~sh
python -ISB twelve.py | diff -u twelve.log -
python -ISB repeat.py | diff -u repeat.log -
~~~

The proof depends on the earlier research drafts linked inside it. General optimality is open.
## A necessary rotation

[Four-page continuation](aligned.pdf) · [LaTeX](aligned.tex). At mass $15.995$ or higher with any nonintegral squared distance, every allowed pair of selections must retain a nonzero reduced character on its selected even lattice. In particular its even part must meet at least two classes of the outer selection. The new count also shows how to combine many quarter-turn tests. For any collection of these characters, weight the root counts by the detected mass. The total loss in the pair estimate is bounded by the fraction of directions in the union, with each direction counted once. Lemma 3 gives the inequality.

~~~sh
python -ISB aligned.py | diff -u aligned.log -
python -ISB aligned_cross.py | diff -u aligned.log -
~~~

The two checks use different price enumeration and word summation methods. The second also checks the final numerical margins.
