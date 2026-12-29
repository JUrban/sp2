# First nonintegral products

[Five-page paper](order.pdf) · [TeX](order.tex) · [Initial plan](plan.md)

Order the vectors in any list of radius-two vectors in $\mathbb R^{16}$. In each column of the Gram matrix find the first nonintegral entry. There are at most **64 different rows** containing such entries, with at most **45** containing first entries in $(-2,-1.8]$. Theorem 1 works in arbitrary dimension on rectangular arrays of inner products. Proposition 2 gives a weaker bound with explicit tolerances. The [rightmost pivot proof](../pivots/README.md) now gives the same row limits with explicit tolerances.

Theorem 5 turns the bound into inequalities on triples of contacts with a spacing assumption on products. The key is to choose the order by height and use an extra cap for selecting first entries. One cost counts scores that collide at the same row. The second counts competitors for the same column. Distinguishing those events matters.

## Reproduce the two inequalities

Run in this directory with Python 3.11 or later. These checks use only integer arithmetic and the Python standard library. The array of [two choices of thresholds](scores.json) is a witness. Any choice passing the verification works.

~~~sh
python3 -SB caps.py
python3 -SB slices.py
~~~

Compare [polar coordinates](caps.log) and [conditioning](slices.log). Each calculation gives an upper bound on the reciprocal of the single-score coefficient followed by seven upper bounds in units of $10^{-10}$. The first takes about ten seconds here and the second about two minutes. The resulting inequalities require no modeling assumptions on the distribution of triples. The geometric hypothesis in Section 2 remains essential for this application.
