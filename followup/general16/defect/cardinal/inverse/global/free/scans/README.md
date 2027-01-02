# The stronger free energy conjecture fails

[Six-page proof](scans.pdf) · [LaTeX](scans.tex) · [Checker](costs.py) · [Output](costs.log) and [second run](strict.log) · [Search notes](plan.md)

The [signed cardinal energy](../../README.md) at diagonal value $c=45/128$ falls below **88%** of the proposed sharp bound when arbitrary positions are allowed. The least coefficient $t_*$ of the modular Fourier correction satisfies
$$
                         0.257<t_*<\infty .
$$
**No packing improvement.** Each site in these configurations has **32 neighbors closer than two**. The weighted question for two-separated sets and the ordinary sphere packing question both remain open.

## Construction

Use the [Nordstrom–Robinson code](https://errorcorrectionzoo.org/c/nordstrom_robinson) on 16 coordinates and take all its integer lifts modulo two multiplied by $\sqrt{a/2}$. These are 256 translates of a cubic lattice. Every site has 32 neighbors at squared distance $2a$ and 7168 at squared distance $3a$.

* At $a=4/3$, the diagonal plus all positive pairs already fall short of the target. It suffices to check $C(\sqrt{8/3})<0.00583$.
* At $a=11/8$, using all pairs through squared distance $10a$ and dropping the nonpositive tail gives a ratio below 0.88.
* At $a=15/11$ even adding the positive Fourier cost with coefficient 0.257 does not suffice. The average distance counts give identical coefficients after a discrete Fourier transform. Poisson summation therefore permits a positive series in the reciprocal variable, making the error bound simple.

The construction came from minimizing a quadratic on the original 256-label simplex. Allowing one forbidden partner per occupied label gave a matching on sixteen labels. The binary realization above has a short independent verification.

## Consequences

The [free ground states](../README.md) exist at mean mass density greater than $(1/16)/0.88$. At the critical cost, the [transition theorem](../../price/critical/README.md) now implies existence of a nonreference state at the target mass density. The [exterior determination theorem](../../price/critical/residue/cone/README.md) constrains it. The example alone does not determine the critical state or the optimum value.

## Reproduction

Use Python with python-flint and assertions enabled. The checker has no imports from other project files. All powers and distance counts in the binary code are checked exactly. Analytic inputs are from the signed cardinal, inverse, modular and global minorant drafts. Both the argument and the inputs await independent review.

~~~sh
python3 -B costs.py | diff -u costs.log -
python3 -B costs.py --strict | diff -u strict.log -
~~~

The two settings vary precision, number of theta terms, integration mesh, upper limits and the number of reciprocal shells. The numerical search has no role in the proof.
