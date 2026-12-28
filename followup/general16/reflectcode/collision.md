# Counting excess charges at the three cube neighbors

The [refined class argument](cube.md) charges a fraction $1/3$ of the long weight for an input pair with incident nonzero labels. The following estimate allows a larger charge on some of them. All norms in this note are in the metric divided by two, so $s_u=\|u\|^2$ and the threshold for allowed labels is one. One line always means one antipodal pair, with proportional pairs of different lengths counted separately.

Choose $1/2<q<2/3$, $L=3-q$ and $B>L$. Fix a long output $w$ with parameter $b$ in $[L,B]$ and label $d=A_{12}$, renumbering as needed. Suppose there are three distinct short companions $u_i$ at the three neighbors of the cube vertex for $w$. Set $a_i=s_{u_i}$ and $z_i=a_i+b-4\ge0$. Count the long outputs for which

$$
 \sum_{i=1}^3 z_i < 2(b-L). \tag{1}
$$

The bounds below are **total**, across all classes and all ten choices of $d$.

## Recovering the neighbors

Orient the three $u_i$ so that all $(u_i-u_j)/2$ have allowed labels. For each of the three complementary indices define
$$
 x_i=(u_j+u_k)/2,\qquad \{i,j,k\}=\{1,2,3\}.
$$
Their three labels are distinct elements of $F$, precisely the three not used in $d$. This follows from the three distinct even nonzero differences of the cube vertices. By (1),
$$
 s_{x_i}\le(a_j+a_k)/2-1\le 3-b+\tfrac12\sum_j z_j<q .
$$
Conversely the three signed vectors recover the label $d$ and the three lines by $u_i=x_j+x_k-x_i$. Simultaneous negation has no effect. Three vertices among the four in one parity of a cube have a unique common neighbor in the other parity, because each vertex in the other parity is adjacent to all except its opposite. This recovers the vertex of $w$ as well as its class in $M/2M$. To see that the vertex assignment is unambiguous, once the $u_i$ are given one may take any of them as the class representative.

## A trace estimate with unequal lengths

List all $n$ lines of labels in $F$ with parameters $r_i\le q$. Suppose $n\ge3$. Write
$$
 h=2q-1,\qquad \alpha=h/(2q),\qquad D_i=(q-r_i)/h.
$$
For distinct lines both signs of their sum are nonzero with allowed labels. Thus $r_i+r_j\ge1$ and the squared cosine of their angle is at most
$$
 \frac{(r_i+r_j-1)^2}{4r_i r_j}
 \le \alpha^2(1-D_i-D_j).
$$
Indeed $t=2q-r_i-r_j$ lies in $[0,h]$ and $r_i r_j\ge q(q-t)$, so it suffices to use $(h-t)/(q-t)\le h/q$. Apply Cauchy–Schwarz to the nonzero eigenvalues of the Gram matrix of **unit** representatives. Then
$$
 \frac{n^2}{16}\le n+\alpha^2(n-1)(n-2\sum_i D_i).
$$
In particular $n\le (1-\alpha^2)/(1/16-\alpha^2)$ and
$$
 \sum_i D_i\le D(n)=\tfrac12\left(n+\frac{n(1-n/16)}{\alpha^2(n-1)}\right).
$$

There are at most $U=\lfloor 10(n/5)^3\rfloor$ unordered triples with three distinct labels by Maclaurin's inequality on the five label counts. For any one triple the four sign patterns modulo simultaneous negation yield four lines of signed sums, of which each sign choice as input to the reconstruction tests three as $u_i$. Different choices omit different sums. If two choices work, take the larger of their two long parameters $b$ and set $v=b-L$. The sum of the three tested parameters at that choice is less than $3(1+q)-v$ by (1). The omitted one is tested at the other choice with $v'\le v$, so it is less than $1+q+v'$ by nonnegativity of the other two $z_i$. Together the four parameters sum to less than $4(1+q)$. Their sum is four times the sum of the three $r_i$, even if two signed sums give the same line. Consequently the sum of the three $D_i$ exceeds one. Each line belongs to at most $6((n-1)/4)^2$ of the unordered triples by the same averaging argument on the other four labels. Thus the number of signed triples that can occur is at most
$$
 U+3\min\left(U,\left\lfloor6((n-1)/4)^2 D(n)\right\rfloor\right).
$$

## Number of long outputs per signed triple

The Gram matrix of $x_1,x_2,x_3$ dominates $(1-q)I$. In fact the diagonal entry minus the sum of the absolute off-diagonal entries in row $i$ is at least
$$
 r_i-\sum_{j\ne i}(r_i+r_j-1)/2\ge 1-q.
$$
The transformation from the $x_i$ to the $u_i$ has eigenvalues $1,-2,-2$, so the Gram matrix for the $u_i$ has the same lower bound. Let $P$ denote orthogonal projection onto their three-dimensional span. Compatibility gives $|\langle w,u_i\rangle|\le z_i/2$. Consequently
$$
 \frac{\|Pw\|^2}{b}\le\frac{\sum z_i^2}{4b(1-q)}\le
 \frac{(b-L)^2}{b(1-q)}\le V=\frac{(B-L)^2}{B(1-q)}.
$$
Every long output for this triple has the same vertex. Thus every pair is compatible and the absolute cosine is at most $\ell=(B-2)/B$, by increasing both parameters to $B$ in the bound $(b+b'-4)/(2\sqrt{bb'})$. This last monotonicity holds for $B<4$, as assumed here. The Gram matrix of the $m$ normalized long outputs has squared Frobenius norm at most $m+m(m-1)\ell^2$. The Gram matrix after projecting off the span is smaller in positive semidefinite order, so its squared Frobenius norm is no larger. Its trace is at least $(1-V)m$ and rank at most thirteen. For $V<1$ and positive denominator this gives
$$
 m\le\frac{1-\ell^2}{(1-V)^2/13-\ell^2}.
$$

## Applying the count

Let $C$ denote the product of the integer bound for $m$ and the largest signed triple bound over the allowed $n$. The [fraction calculation](count.py) gives $C=161625$ for $q=5/8$ and $B=62/25$ and $C=222700$ for $q=63/100$ and the same $B$. See [all tested pairs](count.log).

Let $\eta\ge0$. Require $H_A(b)\le-6\eta$ on $[L,B]$ in addition to the nonpositivity on $[2,\infty)$. For the cyclic wedge with two incident labels, replace $H_A(b)/3$ by
$$
 H_A(b)/3-\eta W(a,b).
$$
Use $W=0$ outside $[L,B]$. On this interval put $u=(b-L)/(B-L)$ and
$$
 W(a,b)=\max\left(-2,\frac{27}4 u(1-u)
        \left(u-\frac{3(a+b-4)}{2(B-L)}\right)\right).
$$
Each $W\le1$. For one or two companions the sum of the substituted terms is at least $H_A(b)$. With three companions the same holds whenever $\sum W\le0$. If $\sum W>0$, no term can be $-2$, and (1) follows immediately. The loss is at most $3\eta$ at each such long output, hence at most $3\eta C$ overall. Same-vertex companions cannot coexist with a cube neighbor. This completes the justification of the price in the numerical objective. No sharp five-translate conclusion follows until the continuous inequalities are proved with a sufficiently small objective.
