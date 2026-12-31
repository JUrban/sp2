# A directional estimate at larger widths

[Earlier sharp estimate](../direction.pdf) · [First arithmetic check](longer.py) · [Output](longer.log) · [Second check](other.py) · [Output](other.log)

Let $y$ be a site of a packing of unit balls in dimension sixteen. Write
the other sites as $y+\sqrt{4+x_i}\,u_i$ with $u_i$ unit and $x_i\ge0$.
Set $w_i=(1-x_i/h)_+$. For all $v\in\mathbb R^{16}$ set $L=|v|^2/2$.
Then
$$
 \sum_i w_i\left(((v\cdot u_i)_+)^2-L\right)_+\le K L
$$
at each of the following widths, strictly for $v\ne0$.
A row also applies to every smaller positive width. The middle column
bounds the number of positive summands.

| Width $h$ | Number $n$ | Allowance $K$ |
|---:|---:|---:|
| $2/7$ | 46 | 1.006 |
| $3/10$ | 46 | 1.010 |
| $1/3$ | 49 | 1.023 |
| $4/11$ | 51 | 1.038 |
| $2/5$ | 53 | 1.060 |
| $4/9$ | 57 | 1.211 |
| $1/2$ | 61 | 1.493 |
| $2/3$ | 79 | 2.691 |

For comparison the previous result has sharp allowance one up to
$h=4/15$. The argument below uses the number of **positive**
eigenvalues of a matrix with nonpositive off-diagonal entries.
It bypasses random subsets. We do not claim these new constants are sharp.

## A trace inequality

Use any dimension $d$. Normalize $L=1$ and retain only contributors,
so $1<z_i=v\cdot u_i\le\sqrt2$. Write $a_i=1-w_i$, $g=h/4$,
$b_i=\sqrt{1+g a_i}$, $D_i=1-g a_i$, $t_{ij}=u_i\cdot u_j$.
For $0<g<1$ and $i\ne j$,
$$
 2t_{ij}\le\frac{4+x_i+x_j}{\sqrt{(4+x_i)(4+x_j)}}
  \le\sqrt{1+(x_i+x_j)/4}\le b_i b_j .
$$
Also $2t_{ij}\ge z_i z_j-\sqrt{(2-z_i^2)(2-z_j^2)}>0$.
Thus $C_{ij}=b_i b_j-2t_{ij}$ is between zero and $1+g$.
Put $C_{ii}=0$. For any $p_i\ge0$,
$$
 \sum_{i,j}p_i p_j C_{ij}\ge
 \tau\left(\frac{(\sum_i p_i)^2}{d}-\sum_i p_i^2\right),
 \qquad \tau=\frac{(1-g)^2}{1+g}.                     \tag{1}
$$

Indeed $2(t_{ij})-bb^\top=\operatorname{diag}(D_i)-C$ has at most
$d$ positive eigenvalues since it is nonpositive on the kernel of
the Gram matrix. Multiply on both sides by the diagonal matrix
with entries $\sqrt{p_i/D_i}$. The resulting matrix also has at
most $d$ positive eigenvalues. Its trace is $\sum_i p_i$, so its
squared Frobenius norm is at least $(\sum_i p_i)^2/d$ by Cauchy
on its positive eigenvalues. Its diagonal contributes $\sum_i p_i^2$,
and off the diagonal
$C_{ij}^2/(D_iD_j)\le C_{ij}/\tau$. This proves (1).

## Reduction to two cubics

Set
$$
 M=\sum_i w_i,\qquad H=\sum_i w_i z_i^2,\qquad
 p_i=w_i z_i,\qquad B=gM-1.
$$
Projection, the Gram matrix decomposition and Cauchy give
$$
\begin{aligned}
 H^2&\le 2\left|\sum_i p_i u_i\right|^2\\
 &\le M\sum_i w_i z_i^2(1+g a_i)
      +\sum_i p_i^2(1-g a_i)-\sum_{i,j}p_i p_j C_{ij}\\
 &\le (M+1)H+B(H-\sum_i p_i^2)-\sum_{i,j}p_i p_j C_{ij}.
\end{aligned}
$$
When $B\le0$ this gives $H-M\le1$ for nonempty lists. For $B>0$
write $T=\min(B,\tau)$. Use (1) with coefficient $T/\tau$ and
nonnegativity for the remainder. By $\sum p_i^2\ge(\sum p_i)^2/n$
for an upper bound $n$ on the number of summands,
$$
 H(H-M-1-B)+\left(\frac T d+\frac{B-T}{n}\right)
   \left(M+\frac{207}{500}(H-M)\right)^2\le0.            \tag{2}
$$
Here $z_i-1=(z_i^2-1)/(z_i+1)\ge(207/500)(z_i^2-1)$.
For fixed $M$, the left side increases strictly on $H\ge M+1$,
since the derivative of its first term is at least $M+1-B>0$.
It suffices to check
$$
 (M+K)(K-1-B)+\left(\frac T d+\frac{B-T}{n}\right)
             (M+207K/500)^2>0,\qquad 1/g\le M\le n.  \tag{3}
$$
This is cubic on each side of $M=(1+\tau)/g$.

## Support bound and arithmetic

Return to $d=16$. The exact separation fraction in the first
display of the trace argument increases in each $x_i$ on $[0,h]$.
Thus $t_{ij}\le(1+c)/2$ for $c=g/(1+g)$. With two or more
contributors, none is parallel to $v$ since $(1+c)/2<1/\sqrt2$.
Project perpendicular to $v$ and normalize. The projected products
are at most $c$. Indeed the derivative of
$(t-xy)/\sqrt{(1-x^2)(1-y^2)}$ in $x$ has the sign of $tx-y<0$
on $x,y\ge1/\sqrt2$, $x,y<1$, $t\le(1+c)/2$.
Use $x=y=1/\sqrt2$ for the upper estimate.

Put $s=(1+c)/(1+15c)$. The polynomial $(t-c)(t+s)^2$ is nonpositive
on the projected products of distinct points. Its coefficients
of $t,t^3$ are nonnegative since $s\ge2c$. Each of their sums over
all ordered pairs with repetitions is nonnegative by tensor powers.
The sum of squared products is at least the squared cardinality divided
by fifteen. Thus the cardinality is at most
$$
 \left\lfloor\frac{(1-c)(1+s)^2}{(2s-c)/15-cs^2}\right\rfloor ,
$$
which gives the middle column, with positive denominator throughout.

Run these in the present directory with assertions enabled.

~~~sh
set -eo pipefail
python -ISB longer.py | diff -u longer.log -
python -B other.py | diff -u other.log -
~~~

The first test uses positive cubic Bernstein coefficients after
rational subdivisions. The second uses Sturm sequences with $B$
as the variable and requires python-flint. They share the three
columns of input numbers.
