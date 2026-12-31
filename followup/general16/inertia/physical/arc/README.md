# A fourth moment inequality on a wider frequency band

**[Proof](wider.pdf)** · [Source](wider.tex) · [Plan](plan.md) · [The six-frequency test](../joint) · [Earlier obstruction](../gaps)

The example that passed a whole family of tests in the earlier obstruction fails a new one. The new comparison for arbitrary unit ball packings in 16 dimensions reads

$$
 \int Y\,d\beta+(1-b)R_0\int_I\widehat E^2\,d\beta<5357312,
 \quad I=[1.8769,2.7225],\quad s=|\xi|^2 .
$$

Here $\beta$ is the squared-radius image of the Fourier transform of the mean offsets per site, less the density atom at zero. The first page of the paper gives the table defining $Y$ on $I$. Equation (2.1) gives its negative off $I$. The density term on the left is nonnegative.

* A peak of mass at least 696.75 in $[2.085,2.35]$, mean squared frequency at most $2.22443812+.00005$ and root mean square offset from $2.22443812$ at most $.005$ forces the rest of the spectrum to cost more than 300000 in this test.
* All four exact positive Fourier pairs at number density .09484 fail, as does every convex combination. Spread the peak as above and vary the four extra shells anywhere in their respective intervals in Theorem 3. Even increasing the cost outside $I$ by 1900 cannot save the examples. The verification includes the nonzero continuous part of each example.
* The argument places **no assumption of discrete spectrum or periodicity** on the packing. It allows averaging on growing balls and cubes along a subsequence. It gives a constraint on the spectrum. There is still no proof that an arbitrary denser packing must meet the concentration and exterior cost requirements for a contradiction.

## What changes in the proof

In physical space clip to unequal levels, replacing the square $F^2$ by $F^2-146F$. The extra terms are pair statistics. In the lower bound a single matrix at each auxiliary degree pays for every output of the spherical projections. Interpolate the individual translated plane waves at 52 lengths **before squaring**. The resulting errors are independent of the number of frequencies and the size of the period cell. For each of the 221 angular degrees a polynomial kernel of two radial variables is then enough. A positive and negative factorization with checked residuals controls all those kernels together.

## Verification

Run the following from this directory. The checked environment used Python 3.12, python-flint 0.9.0 and NumPy 2.5.5. Use Python assertions.

~~~bash
bash verify.sh
bash verify.sh --all
~~~

The first runs seven comparisons for the new work, including the direct finite test in [joint](../joint). The second adds the positivity, earlier obstructions and other supporting calculations. Both scripts compare the output to the committed logs. The key individual check is

~~~bash
python -B band.py 4
~~~

The optional integer sets the processes for the node calculation, which otherwise runs serially. [constants.py](constants.py) verifies the scalar sampling bounds and the two transfer errors. [nodes.py](nodes.py) bounds the angular series at the 1378 pairs. [forms.py](forms.py) assembles the Chebyshev matrices, with all radial Bessel products through degree 22. [split.py](split.py) uses a numerical diagonalization as a source of candidate factors. All residuals, the price polynomial and the constant-mode tangent are computed again in real balls. [band.py](band.py) checks the final pointwise table on a subdivision. Eigenvectors can differ across platforms. The check allows different factors, and the number of cells in a successful log may depend on the platform. Three different OpenBLAS targets gave the same table and cell counts here.

[models.py](models.py) checks the input data and the cost of each perturbation, using the [two independent exterior integrations](../joint). The imported seven-page density result is only needed for $b\le1$. The argument can instead be read as applying directly when the number density is at most $.09487804109699087$.
