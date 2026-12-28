# An interval criterion for two translates

[Centering and notation](../README.md) · [Uncolored cyclic proof](../../../solo16/single/single.pdf)

The [replay script](replay.py) checks this criterion on the supplied chain. The formulas here do not assume any lower bound on the shortest dual vector.

## Setting

Let $Y=L\cup(t+L)$ be two distinct translates of a full lattice in dimension sixteen with minimum separation two. Suppose
\[
  0<b_-\ \le\ \beta=\operatorname{dist}(2t,L)^2/4\ \le\ b_+\le1/4.
\]
Write $t=u+v$ with $2u\in L$, $|v|^2=\beta$ and put $e=v/|v|$. Since $u\notin L$, the centered lattice $\Gamma=L\cup(u+L)$ has the same number density as $Y$. Label the two classes of $\Gamma/L$ by $0,1$. Use $s=|x|^2/4$ and $q=(x\cdot e)^2/|x|^2$ for a nonzero vector $x$. Define
\[
 r_i=1-i b_+/4,\qquad T_i=2-(2-i)b_+/4,\qquad i=0,1.
\]
A line of label $i$, meaning a pair $\{\pm x\}$ counted once, satisfies $s\ge r_i$. For label one, $|x\pm v|\ge2$ gives the extra bound
\[
             q\le (s-r_1)^2/(s b_-).
\]
A sharper condition used in the checker is the union of the following two domains for $b=b_-,b_+$,
\[
 s\ge 1-b/4,\quad 0\le q\le 1,\qquad
 q\le \frac{(s-1+b/4)^2}{s b}.
\]
Indeed $s\ge1-\beta/4+\sqrt{\beta}\sqrt{sq}$. At fixed $sq$ the right side is concave in $\beta$ so for at least one endpoint the right side is no larger. Either endpoint domain implies the weaker displayed bound. The checker uses a rational splitting point close to $s=(1+\sqrt b/2)^2$. Below the split it drops $q\le1$ and above it drops the rational bound, so the split need not be exact.

In each of the $N=65535$ nonzero classes modulo $2\Gamma$ at most one line is short, meaning $s<T_i$ for its label. In fact for distinct lines in one class the half-sum and half-difference are nonzero and have equal labels for class label zero, opposite labels for class label one. Their parameters sum to at least $T_i$. By the parallelogram law the original two parameters sum to at least $2T_i$.

## Fourier part

Set $U_j^m(t)=L_j^{m-1}(t)/\binom{j+m-1}j$ and for each label take
\[
 P_i(t)=\sum_j z_{ij}U_j^8(t),\qquad A_i(t)=\sum_j a_{ij}U_j^{10}(t).
\]
Let $D_i(t)=P_i(t)+t A_i(t)/256$. Write $D_i^\#,\ A_i^\#$ for the polynomials with the signs of odd-index coefficients reversed in the respective $U^8,U^{10}$ expansions. Use
\[
 f_i(x)=e^{-8s}\big(P_i(16s)+sq A_i(16s)\big),
 \qquad
 F_i(w,q)=D_i^\#(w)-(16q-1)\frac{w}{256}A_i^\#(w).
\]
At the origin take $f_i(0)=P_i(0)$. For the Fourier transform with phase $-2\pi i x\cdot\xi$, the transformed function is
\[
  (\pi/2)^8 e^{-w/2}F_i(w,q),\qquad w=\pi^2|\xi|^2,\quad q=(\xi\cdot e)^2/|\xi|^2 .
\]
Indeed the spherical mean of $q$ is $1/16$, and $(16q-1)|x|^2$ is harmonic homogeneous of degree two. The Gaussian Laguerre transform on that component uses dimension twenty, with a minus sign and the scale factor $\pi^2/4$ multiplying the harmonic polynomial evaluated at $\xi$. Require
\[
 F_0(w,q)\pm F_1(w,q)\ge0\qquad (w\ge0,\ q=0,1),
 \qquad U=F_0(0,0)+F_1(0,0)>0.
\]
Both signs hold on $0\le q\le1$ by affinity. Poisson summation on $\Gamma$ with the trivial character and the sign character of the label gives
\[
 \sum_{x\in\Gamma} f_{i(x)}(x)\ \ge\ (\pi/2)^8\, U/(2\operatorname{covol}(\Gamma)).
\]

## Angular part

For $s\in[r_i,T_i]$ put $h=(s-r_i)/(T_i-r_i)$ and set
\[
            V_i(s)=(1-h)\big(\mathcal T_j(2h-1)\big)_{0\le j<k},
\]
where $\mathcal T_j$ are the Chebyshev polynomials of the first kind. Write $Z_j$ for the zonal polynomial of degree $2j$ in dimension sixteen normalized at one. Use positive semidefinite matrices $G_j$ whose last $2k$ coordinates are the two blocks indexed by the labels, and which may have one extra first coordinate denoted $*$. Absent entries in that row and column are read as zero. Write $g=\sum_j G_j[*,*]$. The single-line angular term and the pair term are
\[
 \begin{split}
 R_i(s,q)&=\sum_j\big(Z_j(\sqrt q)G_j[*,i]V_i(s)
                +V_i(s)^\top G_j[i,i]V_i(s)/2\big),\\
 K_{ij}(r,s,a)&=\sum_\ell Z_\ell\left(\frac{r+s-a}{2\sqrt{rs}}\right)
                  V_i(r)^\top G_\ell[i,j]V_j(s).
 \end{split}
\]
On distinct short inputs $x,y$ with the two labels, parameters $r,s$ and $a=\min(|x\pm y|^2)/4$, the argument is the absolute cosine. The sum of $R$ over short lines and $K$ over unordered pairs of different short lines is at least $-g/2$. This follows by the addition theorem, adding the fixed direction $e$ as the extra row in every applicable degree.
## Sign conditions and conclusion

Use $0<\tau\le3/10$. For each label use a class budget $B_i$, a charge $\gamma_i$, a long-line price $w_i$ and a polynomial $\omega_i(s)$ on $[T_i-\tau,T_i]$ with $\omega_i(T_i-\tau)=0$, extended by zero below that interval. Take these data nonnegative. Put
\[
 \rho_i(b)=(1-(b-T_i)/\tau)_+^2\quad(b\ge T_i),\qquad
 H_i(b)=2N e^{-8b}P_i(16b).
\]
Require for $b\ge T_i$
\[
   A_i(16b)\le0,\qquad H_i(b)\le w_i\rho_i(b)
\]
and for every integer $m\ge0$
\[
 \begin{split}
 mw_i-\binom m2\gamma_i&\le B_i,\\
 2N f_i(x)+R_i(s,q)+m\omega_i(s)-\binom m2\gamma_i&\le B_i
 \end{split}
\]
on $r_i\le s\le T_i$ with $q$ subject to the bounds in the setting. The second test is a continuous parameter test.

Take labels $i,j$, $\ell=i+j\bmod 2$, and inputs $r_i\le r\le T_i$, $r_j\le s\le T_j$. Set $b=2(r+s)-a$. Require
\[
 K_{ij}(r,s,a)+\gamma_\ell \rho_\ell(a)\rho_\ell(b)\le0
             \qquad(T_\ell\le a\le r+s).
\]
On $r_\ell\le a\le T_\ell$ require
\[
 \sum_{\mathrm{cyc}}
 \big( K_{ij}(r,s,a)+H_\ell(b)-\omega_\ell(a)\rho_\ell(b)\big)\le0 ,
\]
where the three label-parameter pairs are cycled together and $b$ is recomputed for each term.

These conditions imply the density bound
\[
 \boxed{\quad\frac{2^9}{8!\,U}
 \left(P_0(0)+\frac{g/2+32767 B_0+32768 B_1}{N}\right).\quad}
\]
For a strict improvement over the proposed optimum the fraction must be compared with $\pi^8/(16\cdot8!)$.

## Justification of the grouping

Add the angular sum to the Poisson sum multiplied by $N$. An unordered input pair produces lines of parameters $a,b$ and label $\ell$ in the same class. The map is injective by halving the sum and difference. The output class is nonzero, since distinct short lines cannot share an input class. We have $r+s\ge T_\ell$, so $b\ge T_\ell$. When $a<T_\ell$ the three short lines form a triangle. Cycling gives three input pairs because for each pair the third line is short and the other output is long. The long line in each such pair occurs only once as a long output paired with a short line, by the class uniqueness. Pay its $H$ term from the cyclic test. Its new cost is $\omega_\ell(a)\rho_\ell(b)$.

Every pair of distinct long lines in one class with parameters at most $T_\ell+\tau$ comes from two short lines. So does a pair of one such long line and a short line in the class. In either case the parameters of the half-sum and half-difference add to at most $T_\ell+\tau\le2.3$, each is at least $15/16$, and hence both are less than either short threshold. Thus every cost for a long line in a class with a short line has been included in the cyclic test. When the class has no short line use $w_i\rho_i(b)$. Charge all pairs with two long outputs by the first pair inequality. These give at most minus the product of their two retention probabilities times $\gamma_i$.

Independently retain each long line through $T_i+\tau$ in this class with probability $\rho_i(b)$. The expected value of the applicable single-class test, with $m$ the count retained, bounds the class contribution by $B_i$. Long lines beyond this interval not already included in triangles give nonpositive terms, including all nonzero lines in the zero class. There are $32767$ nonzero classes of label zero and $32768$ of label one. Combining the upper and lower bounds on the sum yields the displayed conclusion.
