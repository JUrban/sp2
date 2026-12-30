# Signed chords and a dilation check

[Sixteen-page proof](slopes.pdf) · [LaTeX](slopes.tex) · [Earlier inequality](../full/README.md)

**Volume comparison.** Let $V$ be the volume of a ball with $N$ centers. After subtracting the credit for stretched contacts and including the entire modular tail, the new signed expression decreases near Barnes–Wall by
\[
  \frac{3889}{4096}\cdot\frac{24576}5(V/16-N)
\]
up to a sum of squares of the local stretch and a boundary term. This holds under sufficiently small local changes of the contact stars, allowing different rotations and nonperiodic placements. The reference can also be one of the known nonlattice packings. Theorem 2 requires a correspondence to the reference. The smallness threshold is existential. The main analytic step is the summation rule (4.4) for a balanced system of long-range interactions.

**What breaks in the full-annulus argument.** In every volume-increasing periodic first-order motion of Barnes–Wall, the earlier positive-part expression including the majorant credit increases by at least $26771/16384$ times the same normalized volume loss. Dilation is the least costly motion at fixed first-order volume loss. Theorem 3 and Section 6 give the one-sided slopes for all possible supercells. The contact calculation for shells six and ten in the reader's note is correct. The proposed extra credit of 34452 per unit of squared dilation does not follow from the old inequality. The new comparison keeps signed chord values on a shorter list of legs.

**A test for arbitrary stars.** Select any neighbors through squared distance
$81/20$ in a packing with minimum distance two. Write $s_i=4+2x_i$
for the squared legs and $d_{ij}$ for their squared chord. With $W$ and $R$
as in [the full annulus paper](../full/soft.pdf), the sum of
$W(s_i)+x_i/50$ is at most
\[
4320+\sum_{i\ne j}\left(R(d_{ij})-\frac{x_i+x_j}{5000000}\right).
\]
In particular all negative values of the polynomial count, including
those on chords between four and six. This version applies before averaging.

Take the same lifted zonal polynomials $T_k$ and coefficients $b_k$ as in
Section 2 of that paper. Put $v=(1,X,X^2)^t$ for $X=40x$. Replace the
matrices by $b_k$ times the symmetric matrices in [radial.txt](radial.txt),
upper triangles in row order, divided by $10^{11}$. Use $a=1$ throughout.
Each rational matrix is positive definite. The corresponding kernel $F$
satisfies the displayed chord estimate termwise for $4\le d\le 16+4x+4y$.
The diagonal $2h(x)-F(x,x,0)$ is at least $W(4+2x)+x/50$, with $h$
given by the first row of the first matrix divided by $b_0$ applied to
$v$. Section 3, up to and including completion of the square, proves the
claim. The square can still be added on the left.

The two exact checks use multiplication and interpolation respectively.
They read the routines in the adjacent [full](../full) directory. The first
needs python-flint and NumPy, the second just standard Python.

~~~sh
python -IB signed.py
python -ISB cross.py
python -ISB shells.py
~~~

**Dilation.** [theta.py](theta.py) encloses the modular slopes by
Taylor integration with real interval arithmetic. The reader's test of
the positive-part inequality correctly detects a factor exceeding **17**.
The derivative rates in [theta.log](theta.log) use a factor $1+\eta$
on squared lengths. Use `python -IB theta.py` with python-flint.
