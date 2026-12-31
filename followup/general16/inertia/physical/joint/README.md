# First test on six spectral spheres

The four exact positive Fourier pairs from [the earlier obstruction](../gaps) have no other spectral mass in the band $I=[1.8769,2.7225]$. The first step was a test on the six relevant spheres. The [wider theorem and proof](../arc/wider.pdf) extend it to diffuse data. These files supply the spatial functions and the matrix corrections for that theorem.

All inputs use separation two, number density and squared frequencies. Use python-flint 0.9.0 with assertions. From this directory run

~~~bash
set -eo pipefail
for k in six angles values dual
do
   python -B "$k.py" | diff -u "$k.log" -
done
~~~

* [six.py](six.py) verifies the spatial estimates with [kernels.json](kernels.json) and [weights.json](weights.json). It uses the gauge code of the [earlier proof](../profilewave.pdf).
* [series.py](series.py) and [angles.py](angles.py) give the lower estimate on those six spheres. The positive matrices of [angles.json](angles.json) account for all auxiliary degrees through 152. After keeping the constant term as in Section 4 of the wider proof, the coefficients $U(s_i)-w_i\Lambda(s_i)$ exceed $-46976,-12476,870,848,-41095,-276494$ respectively, with $A_*<346376$. This calculation uses the positive weights in the key *w* and requires no interpolation between frequencies. Above degree 152 we discard the extra sampling terms and bound $P_d$ by scaled diagonal dominance using scalar costs $1/S_{dd}(s_i,s_i)$. A uniform cost of 50000 covers the tail by retaining just the degree zero Bessel term in $S_{dd}$.
* [values.py](values.py) verifies the excess at each vertex. Even dropping the density gain, the minimum is greater than 65892. The exterior term is checked [a second way](dual.py) by inverse Gaussian transforms. The separate interval proof in [arc](../arc) checks the same four vertices with a simpler table, with a smaller margin and much larger scope.

Everything required for the new test on continuous data is included in [this replay](../arc/verify.sh).
