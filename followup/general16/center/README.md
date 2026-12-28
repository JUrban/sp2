# Replacing two translates by a labeled lattice

Let $Y=L\cup(t+L)$ have minimum distance two, and suppose its number density is at least $1/16$, so the lattice $L$ has covolume at most 32. The earlier [stability argument](../../solo16/sparse/sparse.pdf) handles $\beta=\operatorname{dist}(2t,L)^2/4\le.003364$. The [three-layer certificate](../../solo16/translates/allowance/allowance.pdf) handles $\beta\ge.80865$. This note records an approach to the gap. The [rational certificate chain](axis/README.md) now extends the lower end through $\beta=.01549$.

## Centering

Write $t=u+v$ with $2u\in L$, $|v|^2=\beta$ where $0<\beta<1$. Then $u\notin L$ by packing. Set $\Gamma=L\cup(u+L)$, with labels $i=0,1$ respectively. This is a lattice of covolume at most 16. Let $s=|x|^2/4$ and $h=(x\cdot v)/(2\sqrt\beta)$. For nonzero $x$ of each label the conditions are
\[
  i=0:\ s\ge1,\quad |h|\le s/(2\sqrt\beta),\qquad
  i=1:\ s\ge1-\beta/4,\quad |h|\le(s-1+\beta/4)/\sqrt\beta .
\]
Always $|h|\le\sqrt s$. The first inequality on heights uses the choice of a nearest lattice point to $2t$. The second uses $|x\pm v|\ge2$. In particular odd vectors at their minimum must lie exactly in the hyperplane perpendicular to $v$.

## Parity

Count lines in $\Gamma$ with their labels. The labels descend to the $2^{16}$ classes modulo $2\Gamma$. There are 32767 nonzero even classes and 32768 odd ones. Take thresholds
\[
          B_0=2-\beta/2,\qquad B_1=2-\beta/4.
\]
If two distinct lines of label $i$ are in the same class, their parameters sum to at least $2B_i$. The half-sum and half-difference are nonzero and have the same label when $i=0$, opposite labels when $i=1$. So a class contains at most one short line, meaning $s<B_i$.

One can now apply the [cyclic argument](../../solo16/single/single.pdf) with two triangle types 000 and 110 and with separate budgets for the two colors. For distinct short inputs of labels $i,j$ and parameters $r,s$ both outputs have label $l=i+j\bmod 2$ and $r+s\ge B_l$. If the smaller output is short the three lines give a triangle in the appropriate list. Count every pair of long outputs in one class within $\tau$ of the threshold by recovering the two input lines. Both inputs are short for $\tau\le.3$ and the present range of $\beta$, since their parameters sum to at most $B_l+\tau$. For $l=0$ the two inputs are both at least $1-\beta/4$ and for $l=1$ the input with label 0 is at least one. The zero class has no short or charged line since its smallest possible parameter is $4-\beta$.

For Poisson summation on the labeled lattice, take even functions $f_0,f_1$ with $\widehat f_0\pm\widehat f_1\ge0$. The sum on both labels is bounded below by
$(\widehat f_0(0)+\widehat f_1(0))/(2\operatorname{covol}(\Gamma))$ by splitting into a sum on the lattice and a sum with its sign character.

## Testing the axis

First take angular Gram matrices with the label and radial basis as indices and the direction $e=v/|v|$ as a further vector at which to evaluate the degree 2 harmonic. A second test adds $s\cos^2(\theta)$ times a polynomial to each physical Gaussian, where $\cos(\theta)=h/\sqrt s$. Splitting into the radial and degree two parts gives ordinary Laguerre transforms in dimensions 16 and 20. Require that the new polynomial have nonpositive sign on long lines to keep the previous triangle test valid.

A stronger test lets both input vectors contribute their heights. For a harmonic evaluation vector $Y_j$ in even degree at a direction $p$, add features
\[
              Y_j(p)\otimes e,\qquad
              (p\cdot e)Y_j(p)\otimes p.
\]
Both are unchanged by reversal. Their Gram entries for two inputs are of degree at most two in the heights at fixed lengths and mutual angle. The sum over a triangle is a quadratic in two heights, since the signed vectors sum to zero. Maximize it on the hexagon, possibly degenerate,
$|a|\le H_x,\ |b|\le H_y,\ |a+b|\le H_z$ given by the three height bounds. By homogeneity of the nonconstant part, one needs just the origin and the edge maxima. The univariate maxima on each edge take only the endpoints and possibly one critical point. These observations can be tested before building a rigorous multivariable sign verifier.
## First experiment

The centering step was also considered in the earlier [folded-lattice work](../../solo16/translates/plan.md). The search here combines the different threshold in each parity, separate radial functions, the varying heights above and the common height relation on triangles. It uses a second degree and the degree zero components evaluated on the axis. At a long line we can discard the nonpositive axial contribution. In the triangle calculation only the Gram terms then need the heights.

The [script](tied.py) is exploratory. The [scanner](mark.cc) supplies candidate constraints. It uses the quadratic maximization in the heights at the given lengths, while the length variables are sampled and refined numerically. Use Python with NumPy, SciPy, CVXPY and CVXOPT, and run in this directory.

~~~sh
base=$(cd ../../solo16 && pwd)
export PYTHONPATH=$base:$base/universal/search
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared mark.cc -o mark.so
COL=1 AX=1 E=1 DENSE=32 IT=12 python -B tied.py .003364 59 6 6 first
COL=1 AX=1 E=1 DENSE=32 IT=14 INIT=first python -B tied.py .003364 59 6 6 second
~~~

Starting without saved cuts, the first twelve fits ended at 0.0143431 with remaining positive residuals. After eight more rounds adding constraints the objective reached 0.0147168, already above the target 0.0147081644. Other starts at $\beta=.02,.10,.35$ also overshot. Neither a proof of optimality nor an obstruction to better auxiliary functions follows from these experiments.
## Adding angular degrees on the axis

Restart the last fit with more degrees for the axis entries of the angular Gram matrices. This does not alter the degree in the input heights of a two-vector term since the axis itself contributes only to one-vector terms. Run after the preceding experiment.

~~~sh
for count in 4 6
do
  COL=1 AX=$count E=1 DENSE=32 IT=7 INIT=second python -B tied.py .003364 59 6 6 ax$count
done
~~~

Both fits crossed the target again by the fifth solve. After seven solves the objectives were 0.01471513 and 0.01471836 with unsatisfied constraints. These numbers reflect a finite cutting plane experiment. The sequence of cuts can vary with platform. Extending just these axis entries has low priority.
