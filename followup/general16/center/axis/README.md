# Interval checks for a pair of translates

[Mathematical criterion](criterion.md) · [Initial centering experiment](../README.md) · [Related incidence inequality](../link/criterion.md)

## Status

For a packing $L\cup(t+L)$ by two distinct translates of a full lattice with separation two, set $\beta=\operatorname{dist}(2t,L)^2/4$. The [chain of thirty-two rational inputs and logs](chain/) gives **strictly smaller** density than Barnes–Wall on $0.003364\le\beta\le0.01549$. The largest upper bound in this chain is below 0.014708075. Together with [sparse stability](../../../solo16/sparse/sparse.pdf) this proves the sharp bound through $\operatorname{dist}(2t,L)\le\sqrt{.06196}$, with equality only on Barnes–Wall. Research draft, open for independent verification.

The table reports upper bounds rounded outwards. Check all entries and the exact endpoints with `python -B replay.py`. The option `--jobs 3` allows three files to run at once.

| Input | Lower $\beta$ | Upper $\beta$ | Density at most |
|---|---:|---:|---:|
| [01](chain/01.log) | .003364 | .004 | .014703705 |
| [02](chain/02.log) | .004 | .0046 | .014703012 |
| [03](chain/03.log) | .0046 | .0052 | .014703932 |
| [04](chain/04.log) | .0052 | .0057 | .014703973 |
| [05](chain/05.log) | .0057 | .006 | .014702798 |
| [06](chain/06.log) | .006 | .00625 | .014703311 |
| [07](chain/07.log) | .00625 | .00645 | .014704747 |
| [08](chain/08.log) | .00645 | .00665 | .014705757 |
| [09](chain/09.log) | .00665 | .0068 | .014706184 |
| [10](chain/10.log) | .0068 | .0075 | .014696889 |
| [11](chain/11.log) | .0075 | .008 | .014696490 |
| [12](chain/12.log) | .008 | .0086 | .014699529 |
| [13](chain/13.log) | .0086 | .0092 | .014701949 |
| [14](chain/14.log) | .0092 | .0096 | .014701971 |
| [15](chain/15.log) | .0096 | .0098 | .014701265 |
| [16](chain/16.log) | .0098 | .01 | .014702195 |
| [17](chain/17.log) | .01 | .0104 | .014705653 |
| [18](chain/18.log) | .0104 | .0107 | .014706367 |
| [19](chain/19.log) | .0107 | .011 | .014707887 |
| [20](chain/20.log) | .011 | .0116 | .014705128 |
| [21](chain/21.log) | .0116 | .012 | .014705845 |
| [22](chain/22.log) | .012 | .01225 | .014706449 |
| [23](chain/23.log) | .01225 | .01243 | .014707243 |
| [24](chain/24.log) | .01243 | .01256 | .014707874 |
| [25](chain/25.log) | .01256 | .013 | .014700553 |
| [26](chain/26.log) | .013 | .01355 | .014704410 |
| [27](chain/27.log) | .01355 | .014 | .014707526 |
| [28](chain/28.log) | .014 | .01422 | .014708075 |
| [29](chain/29.log) | .01422 | .0146 | .014704689 |
| [30](chain/30.log) | .0146 | .015 | .014706644 |
| [31](chain/31.log) | .015 | .01535 | .014707758 |
| [32](chain/32.log) | .01535 | .01549 | .014707293 |

Inputs 10–19 use degree 99 for the radial polynomials and eight angular basis functions per label. Inputs 20–24 use nine angular basis functions per label. Inputs 25–28 use degree 99 and ten angular basis functions per label. Inputs 29–32 use eleven angular basis functions per label, with radial degree 99 for input 29, 109 for inputs 30 and 31, and 129 for input 32. In generating these inputs, any positive coefficient at the final index of the axial series (option `--trim-axial` of [the exporter](export.py)) was set to zero before verification. A positive coefficient here would have the wrong sign on the infinite ray. Each displayed ratio and every check uses the final exported data.

## Programs

Run in this directory with NumPy and python-flint. Keep the existing tree through the [earlier cyclic verifier](../../../solo16/cyclic/README.md) in place. The scripts need neither a solver nor any numerical fit to check an exported input.

* [Scalar conditions](scalar.py) check the Gram matrices by leading minors, reconstruct the radial and degree-two parts of the Fourier transforms, and certify signs on full rays by positive coefficients after splitting. The radial intervals with variable height are checked by bivariate Bernstein coefficients. The auxiliary polynomial in the height squared has degree at most the highest index of a block with an extra row, or one if that is larger. For a varying rational height bound, multiply by that power of the squared length parameter before converting to polynomials. To clear the exponential use both ends of a Taylor enclosure of $e^{8s}$ on $0\le 8s\le19$. For the discrete charge count check through $1+\lfloor\max(w_i,\max\operatorname{coeff}\omega_i)/\gamma_i\rfloor$. The remaining quadratics are nonincreasing by the bound on Bernstein coefficients.
* [Pairs](pairs.py) use the earlier angular proof on an entire cube for each choice of two labels. Clear the power of $rs$ in the denominator after writing the absolute cosine as $(1-u)(r+s-T_\ell)/(2\sqrt{rs})$ for $0\le u\le1$. In the uncharged test, remove the two nonnegative tapers. For a charge the large output has to be below $T_\ell+\tau$, forcing both inputs within $\tau$ of their minima. Restore the tapers. Check on that reduced cube, skipping boxes only if the charge is identically zero or the sign is proved.
* [Triangles](triangles.py) clear $(rsa)^p$ for angular indices $0$ through $p$ and check each of the two label patterns on a cube. Subdivide each length interval into sixteen equal parts. Keep the order among indices of like label. Evaluate a polynomial majorant for the radial term opposite each vertex on the resulting boxes. In local coordinates in $[-1,1]^3$, that argument varies from its central value by at most $5/32$. The derivatives after removal of the Gaussian are polynomials given by exact first-order recurrences. Use twelve Taylor terms after the constant. Bound the remainder by the maximum exponential and the sum of absolute coefficients of the normalized thirteenth derivative polynomial after recentering on the whole interval. Use orders 255 and 256 for the exponential at rational arguments. Round each monomial coefficient of the local degree-twelve polynomial down in units $2^{-96}$ and add the absolute uncertainty to the constant. Sum the three majorants, multiply by the cleared denominator and convert by three exact integer matrix products. When a charge can apply, bisect boxes straddling its threshold and test both polynomials. A box can also pass if the uncharged test passes since the extra price is nonnegative.

For the Bernstein tests the initial arrays are rounded **down** with exact integer operations. In the triangle tests the angular terms, the negative radial majorants and the optional charge are separately rounded down in units $2^{-39}$ after division by the file scale. Each array has magnitude below $2^{60}$ before adding, so addition and the doubled entries used in midpoint subdivision stay within signed 64 bits. All subsequent halvings also round down. Failed sign attempts can be inconclusive because of the one-sided errors.

## Control case

[Generate an example](example.py) from an earlier uncolored input. The transformation repeats the vector basis in two blocks, adds one unit to the diagonal in file units, discards the first Bernstein control point of the price profile by setting it to zero, and copies the radial data with zero axial terms. Use a small positive parameter $\beta=10^{-9}$. This tests nearly the same bound as the original input with extra domains. The example is deliberately above the target. For this control, omit the final comparison in the scalar program by calling the component checks explicitly.

~~~sh
python -B test_scalar.py
python -B example.py /tmp/center-control.json
python -B -c 'from scalar import Input; m=Input("/tmp/center-control.json"); m.rays(); m.singles()'
python -B pairs.py /tmp/center-control.json
python -B triangles.py /tmp/center-control.json
~~~

The [control log](control.log) gives a density bound of 0.01474390297801917 to the indicated precision. The tests passed on 816 and 2176 initial triangle boxes.
