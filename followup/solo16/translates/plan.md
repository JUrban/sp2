# Two translates of a lattice in dimension 16

Let the centers be $L\cup C$ where $C=t+L$, $t\notin L$, with minimum distance two. Write $D=\operatorname{covol}(L)$, $s_x=|x|^2/4$, $E=2t+L$ and $\beta=\min_{x\in E}s_x$. We want $D\ge32$.

* For $\beta=0$ the packing is a lattice.
* For $\beta\le0.0004$ the [quantitative stability theorem](../stability/stability.pdf) applies.
* For $\beta\ge0.862$ see the [verified bounds](translates.pdf) and [replay guide](README.md). The other programs described below are exploratory.

## Two types of short vectors

Use the lines of $L$ (a pair of opposite vectors) and the **individual** elements of $C$. Use the word short for $s<2$. For both types, two distinct objects in one class modulo $2L$ have $s$-values adding up to at least four. In the case of two elements of $C$ their half-difference belongs to $L$ and their half-sum belongs to $C$. Thus each class contains at most one short object, and the same 21-object bound near two as in the lattice proof applies to both types.

Add angular kernels with matrix blocks at the even degrees for the two colors together. At the odd degrees only the $C$ block is present. Hence a change of sign of an $L$ representative does not affect the kernel. Use three radial functions $f_0,f_1,f_2$ with Fourier transforms $g_0,g_1,g_2$. Poisson summation on the three layers gives a lower bound $(g_0(0)+g_1(0)+g_2(0))/D$ if
\[
  g_0(y)+c g_1(y)+(2c^2-1)g_2(y)\ge0\qquad(-1\le c\le1)
\]
for each $y$. In fact $c=\cos(2\pi y\cdot t)$ at each dual vector. Set $N=65535$. The contributions in units multiplied by $N$ are $H_0=2N f_0$ on $L$ lines, $H_1=Nf_1$ on $C$ and $H_2=N f_2$ on $E$.

A pair of short $L$ lines yields two outputs in $L$, as in the lattice proof. A mixed pair yields two $C$ outputs $y\pm x$, $y\in C$, $x\in L$, again in a common class. The pair is recoverable from the outputs. A pair of elements $y,z$ of $C$ gives a difference in $L$ and a sum in $E$. Each short difference from such a pair belongs to a triangle of type $LCC$, with other wedges the two mixed ones. In either mixed wedge the other $C$ vector is the unique short output. This partitions the corresponding pairs into these triangles. The $LLL$ triangles are as in the lattice paper.

## Three-layer method

The program [strides.py](search/strides.py) uses these observations with extra negative radial terms. Require nonpositive radial terms on every long object of types $L,C$, and on all elements of $E$. Thus we can spend each such term at most once in bounding the angular terms.

* Use the original triangle sum on $LLL$ triples. Each long partner has a unique short companion in its class, so it is used only once.
* In $LCC$ triangles, include the two long partners in $C$. Also include $H_2$ of the sum $y+z\in E$. Given this sum, the short $L$ line $y-z$ is unique since its class modulo $2L$ is determined. The inverse gives the original unordered pair of $C$ vectors. This proves that each charged object in $E$ occurs only once.
* For all remaining pairs of types $LL,LC$ require a nonpositive angular term. For a remaining pair of type $CC$ we have $a=s_{y-z}\ge2,\ b=s_{y+z}\ge\beta$. The option with no further charge just requires a nonpositive angular term. The option with a threshold $T\le\min(2,1+\beta)$ allows a share of the negative $H_0(a)$ when $b<T$. Indeed an $E$ vector with $b<T$ precludes a short line in the corresponding $L$ class since the half-difference and half-sum have length at least two. Also the $E$ vector is unique in its class below this threshold, by applying the parallelogram identity using minima one and $\beta$ for the half-difference and half-sum parameters. So $H_0(a)$ is available, and a fraction $(2-s_y)(2-s_z)$ suffices for the current search.
* The condition on the sum of an $E$ vector and an $L$ vector uses the classes $E/2L$ paired with $L/2L$ by translating by $2t$. The zero class, if involved in the last step, would have $b\ge4$.

Previous variants [tpold.py](search/tpold.py) and [tp2.py](search/tp2.py) keep the original class budgets, with $65535$ lattice classes and $65536$ translate classes, but omit the extra negative terms involving $CC$ pairs.

## Nearest half-lattice point

Let $t=h+u$ with $2h\in L$ and $|u|^2=\beta$. If $\beta<4$ then $h\notin L$. Pass to the covering lattice $L\cup(h+L)$ divided by $\sqrt{1-\beta/4}$. It has a character of order two distinguishing the two layers. Put $q=\beta/(4-\beta)$. Even elements have $s\ge1+q$. For odd elements both choices of sign in the displacement have to be admissible. Thus $s\ge1$ and
\[
  2\sqrt{qs}\,|\cos\angle(x,u)|\le s-1.
\]
Use the cyclic criterion with two colors and augment some harmonic blocks by the direction of $u$. This gives one-variable correction terms depending on the angle to that direction. There are $32767$ nonzero even parity classes and $32768$ odd classes. The Fourier signs for the two polynomials apply to the sum and the difference. See [fold.py](search/fold.py) for the numerical test.

## Search setup

Use the dependencies of [the cyclic search](../cyclic/search/README.md) from this directory. The programs are for discovering inequalities and may leave small sign violations.

~~~sh
cd search
export PYTHONPATH=$(cd ../.. && pwd):$(cd ../../cyclic/search && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
for f in fold tp tpfast ../../cyclic/search/kdy
do
    g++ -O3 -march=native -ffast-math -fPIC -shared "$f.cc" -o "$f.so"
done
IT=10 DENSE=45 NF=4 python -Bu strides.py 1 49 5 6 initial
IT=10 DENSE=45 AUG=1 python -Bu fold.py .003 49 5 6 folded
~~~
## Axial Fourier experiment

In [axial.py](search/axial.py) both radial functions on the covering lattice are replaced by sums of the form
\[
 e^{-X/2}\sum_{j=0}^h \sum_{l=0}^{d-j} c_{jl} (X/16)^j P_{2j}^{16}(t)
      L_l^{7+2j}(X)/L_l^{7+2j}(0).
\]
Here $X=4|x|^2$, $t$ is the cosine with the axis of displacement and $P$ denotes the normalized zonal kernel. The harmonic Gaussian transform multiplies each coefficient by $(-1)^{j+l}$ after changing $X$ to $\pi^2|y|^2$ and taking out the common scale. The solver uses Bernstein coefficients in $t^2$ for the global signs. Auxiliary radial functions dominate the physical functions beyond the short interval and are used in charging output pairs. Compare this with imposing the axial restriction on the harmonic matrices alone.

After the setup above, run a small search with

~~~sh
IT=10 HH=1 AUG=1 TE=1.5e-5 RE=1e-7 BOUND=5 DENSE=33 python -Bu axial.py .02 59 6 6 test
~~~

The run with these parameters, warm-started from the earlier folded grid, approached 0.014946. At squared shift 0.15 a similar search was near 0.01664. They do not prove bounds. They are still above the Barnes--Wall threshold, so a more effective use of the displacement or stronger structure is needed.
