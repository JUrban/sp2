# Signed chords and a dilation check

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
~~~

**Dilation.** [theta.py](theta.py) encloses the modular slopes by
Taylor integration with real interval arithmetic. The reader's test of
the positive-part inequality correctly detects a factor exceeding **17**.
The derivative rates in [theta.log](theta.log) use a factor $1+\eta$
on squared lengths. Use `python -IB theta.py` with python-flint.
