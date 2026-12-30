# Making the signed field positive

[Eleven-page proof](mean.pdf) · [LaTeX](mean.tex) · [Plan](plan.md) · [Interval checker](check.py)

The [signed cardinal function](../README.md) sums to one over every translate and rotation of Barnes–Wall and of the known periodic even equality patterns. Solve
$$
     (1-\Delta/(4\pi^2 a))\,U_a=C .
$$
For $a>0$ the solution is strictly positive everywhere exactly up to a critical value $1.22623103583766<a_*<1.22623103583767$. Above it, the solution is negative far away. The sum over each reference remains one. The proof uses a single imaginary Fourier zero and a radial differential equation.

**A sufficient local test for general optimality** is (1.3) on page one. Use the autocorrelation $B_a=U_a*U_a/16$ and ask if its sum around each packing center, including that center, is at most one. For $a\le a_*$ all summands are strictly positive. This test passes on arbitrary subsets of references. Its general validity is open, as is the corresponding assertion after averaging over centers.

A stronger test requiring $U_a$ itself to sum to at most one at **every position** fails for $3/5\le a\le a_*$ by [four radial blocks](corona/README.md). At the upper endpoint the first 288 points already give a sum above 1.172.

## Why look beyond derivatives?

Theorem 2 gives one saturated periodic packing arbitrarily close to target density from below on which every individual bound of the specified finite order fails at some center. It allows arbitrary positive semidefinite quadratic forms in all derivatives of the original field up to that order. One can choose any mixture of sampling lattices and coefficients after seeing the packing. This also applies to uniform spatial averaging. It leaves the [total energy inequality](../phase/README.md) open.

* For the basic averaged count $T=C*C/16$ the value at squared length ten is negative. At a center of Barnes–Wall simply delete one neighbor on that shell to violate the row bound.
* Any polynomial in the negative Laplacian applied to $T$, with constant term one, still gives a negative value on some shell. Through degree four just five shell values suffice. From degree five on, the leading term at large even squared lengths alternates in sign. Pages 5 and 6 give the asymptotic argument.
* Pages 7 and 8 explain how to keep the counterexamples saturated, take care of all derivatives of a specified order and cover all sampling choices at once. Uniformity over rotations follows by using a large grid with irrational squared spacing.

## Replays

Use assertions and Python 3.10+ with python-flint. Run in this directory.

```sh
python -B check.py
python -B check.py --strict
```

The [first](check.log) and [second](strict.log) enclosures change precision, both quadratures and series lengths. The calculations use the same implementation. The analytic tail estimates and numerical conventions are on pages 9–11. The script calls the power series routine from the [multiplier estimate](../prob/README.md). To include the earlier checks, run the same two commands from that directory as well. The arguments require independent review.
