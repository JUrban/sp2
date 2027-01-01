# A sharp weighted count in eight dimensions

[Seven-page proof](weighted8.pdf) · [LaTeX](weighted8.tex) · [Determinant calculation](dual.py) · [Second calculation](flags.py)

Assume integer squared distances. Real weights $m$ may vary. At each position count its weight plus a sixteenth of the weight at distance one. Call this $Lm$. If $Lm\le b$ at occupied positions, upper uniform weighted density is at most $b$. The same implication holds for the weighted mean in density-realizing balls. Above $32b/(15\sqrt5)$ the whole support lies in a copy of $E_8/\sqrt2$. Both constants are attained. There is also an explicit mean-square bound on failure of the periods at twice the root steps.

## Why this helps with projections

The [earlier result](../projected8.pdf) required a local count everywhere, including vacancies. The new estimate only needs a count at an occupied position. This supplies a known horizontal label when testing a projected packing. Repeated positions are allowed and there is no prescribed bound on the size of a clique.

The spectral part is a local sum of squares. It uses just products between roots. The second part is a lattice inequality. Let $f$ be the number of roots of an even integral lattice $U$ of rank eight. The expression $(16+f)^2\det U$ has minimum 65536, next value 69696 on $A_8$, then 72000 on $A_4\oplus D_4$. Only the last of the seven lattices through that level fails to embed in $E_8$. Here determinant means Gram determinant.

## Verification

Run the following in this directory, with Python 3.10 or later and assertions enabled. Both programs use only the standard library and take no inputs.

~~~sh
set -eo pipefail
python3 -ISB dual.py  | diff -u dual.log -
python3 -ISB flags.py | diff -u flags.log -
~~~

* The [first calculation](dual.log) uses the Hermite table and extensions by dual classes. It chooses the best corner of a parallelepiped, which suffices without finding a closest vector.
* The [second calculation](flags.log) uses the ball integral and exact orthogonal projections with discriminant labels. It handles the root-free case too. Its only initial data in common with the first are standard facts about root systems.

The two programs check the finite determinant step. Neither program checks the analytic proof. This is a research draft for review.
