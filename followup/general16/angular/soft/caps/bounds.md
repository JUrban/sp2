# Exact inputs for the inverted caps

In a packing of separation at least two use a site and its neighbors with squared distances $s<6$. For a neighbor let $x=(s-4)/2$, $r=1+x/2$, $g=r^7$, $a=(1-x)/g$, $b=(1-x)/r^5$, $W=(1-x)(1-x/2)/r^5$. Use $y$ for a second neighbor, $p=r(x)r(y)$ and $d$ for the squared chord between them. The homogeneous lift of $Z_k$ in dimension sixteen is $p^{k/2} Z_k((1+(x+y)/4-d/8)/\sqrt p)$. Multiply each lift by $v(x)^T M_k v(y)$ and sum over degrees zero to eight to get $F(x,y,d)$. Here $v_i(x)=\binom5i x^i(1-x)^{4-i}$, $0\le i\le4$.

* [The table](table.txt) gives the common denominator, then upper triangles of nine symmetric matrices in row order. After dividing, multiply each of the first eight matrices by the coefficient of $Z_k(t/4)$ in $P(t)=(t-1)(t+39/5)t(t^2-1)(t^2-4)/39168$. The last matrix has first row and column zero. The first eight matrices are positive definite and the ninth is positive on the last four coordinates. $F(0,0,d)=P(4-d/2)$.
* Set $h(x)=4320 a(x)v(x)^TM_0 v(0)$ and $\gamma=P(-4)=13680/39168$. Write $D(x)=x^2 W(x)$. The diagonal satisfies $2h(x)-a(x)^2 F(x,x,0)\ge W(x)+\gamma b(x)^2+x(1-x)/300$.
* For a triangle with three squared sides $4+2x,4+2y,4+2z$ in $[4,6]$, the cyclic sum of $a(x)a(y) F(x,y,4+2z)$ is nonpositive.
* For $d$ in $[6,8]$ or $[10,12]$, $F(x,y,d)\le0$.
* For $14\le d\le 16+4x+4y$, put $t=(d/2-4-x-y)/p$, $H(t)=(t^2-4)_+^2/144$. Then
$$a(x)a(y)F(x,y,d)\le\gamma b(x)b(y)H(t)+(D(x)+D(y))/29.$$

[check.py](check.py) proves the four inequalities for $x,y,z$ in the unit interval, with extra terms of size $10^{-7}$ on the last three. The long-chord inequality splits at $t=2$. First use the full square on the whole domain. For $t\le2$ also verify the result with zero in place of the square, parametrizing the region $4x+4y+xy\ge2$ in two parts. In each part vary $d$ from 14 to $12+4x+4y+xy$. [Output](check.log).

These are estimates for averaging. In particular $W$ cannot be bounded at 4320 per star without hypotheses. For ordinary distance variables the vector giving the product $-t$ is $v\mapsto 4v/|v|^2$. The new $H$ makes a local bound possible using four such vectors at a time.
