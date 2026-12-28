# A finite Fourier inequality on the grid with period four

[Three-page paper](quarter.pdf) · [LaTeX source](quarter.tex)

With unit balls, use any subset of the grid of step $1/\sqrt2$ that repeats every four steps in each coordinate. It can have at most $2^{20}$ occupied classes if the mean number of three specified kinds of neighbor at squared distance seven is at most $37/4$ times the mean number at squared distance five. Count all the actual shortest lifts, as explained in the paper. This gives the proposed optimum under this condition. It permits arbitrary subsets and simultaneous perturbations, including nonlattice examples. It does not bound the contribution at squared distance seven in general.

* [Primary integer calculation](check.py) · [Output](check.log)
* [Independent Krawtchouk calculation including Fourier inversion](cross.py) · [Output](cross.log)

Run `python -B check.py` and `python -B cross.py` with standard Python and assertions enabled. Both calculations verify the integer table, including the complete list of zero types and the minimum positive Fourier value. Neither requires numerical optimization.

The search started with the orbit sums in each type $(a,b)$ of the group $(\mathbb Z/4)^{16}$. Give the function value one at zero and require all Fourier values to be nonnegative. Maximizing the value of the transform at zero with no positive off-diagonal charges allowed gives about 3326.55 in one full sampled program, below the desired 4096. Excluding the three types $(14,0),(10,1),(6,2)$ closes that gap. The next step was to keep only entries through $a+4b=18$, look for a strictly positive margin at every squared frequency outside the integer grid and bound the individual charges. Requiring integral weights after scaling by $2^{19}$ gave the displayed table. Its transform becomes negative in a direct trigonometric interpolation off the grid. A proof for longer periods needs new input.
## Numerical search

[Optional generator](find.py) · [Feasibility of the published table](verify.log) · [An example new search](find.log). The generator uses NumPy, SymPy and SciPy with its HiGHS mixed integer solver. It fixes the short support and zero frequencies after the exploratory linear optimization. It uses exact row reduction on the equalities and directly checks the integer output. A run with a time limit can return a different feasible table or no table. In particular no optimality claim about the coefficients follows from a timeout.

~~~sh
python -B find.py --verify --bonus 37
python -B find.py --seconds 6
~~~
