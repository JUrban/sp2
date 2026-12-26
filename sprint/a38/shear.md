# Opposite corners after shearing the Gaussian packets

**Theorem.** Suppose $n=2m$ is an integer, $m\ge10^{24}$, and the finite
set $X$ satisfies
$$
 |X_i-X_j|^2\ge .6366195\quad(i\ne j),\qquad
 \|A_c\|_{2\to2}\le M(1+c^{-m})\quad(c>0).
$$
Here $|x|^2=(\pi/m)\|x\|^2$, $K_c(x)=e^{-mc|x|^2}$,
$A_c(i,j)=K_c(X_i-X_j)$, and $M\ge1$. For $z=a+ib$ on the unit circle,
$a,b>0$ and $D=b/a\ge2.40056$, one has
$$
 |z-i|^m\|A_z\|_{2\to2}\le 2M^{3/4}.
$$
The proof uses [Astra 33's sheared packets](../a33/shear.md) at $p=1$
and [Astra 26's cap method](../a26/three.md). The new step is pairing
the opposite residuals while holding the weighted diagonal fixed.
This avoids any cost for a small residual.

## Four-point sum

Set $\ell=1/(\sqrt{1+D^2}+D)$,
$$
 C=(D-1)/2,\qquad h=C+(1+\ell)/4,\qquad
 \kappa=h+(1+\ell)/4=\sqrt{1+D^2}/2 .
$$
For an ordered array $\bigl(\begin{smallmatrix} i&j\\k&l\end{smallmatrix}\bigr)$
write $P=X_i-X_j$, $V=X_i-X_k$,
$G=X_i-X_j-X_k+X_l$. The sheared packet identities of Astra 33
with $v=A_z u$ and arbitrary complex $u$ give
$$
 (2a)^m\|v\|_4^4=\langle H,F\rangle,\qquad
 \|F\|^2\le 2M\ell^{-m}\|v\|_4^4,\qquad
 \|H\|^2\le\sum_{ijkl}|u_i u_j u_k u_l|e^{-mE},
$$
where
$$
 E=C|G|^2+\tfrac12(|P|^2+|G-P|^2)+\tfrac\ell2(|V|^2+|G-V|^2)
 =h|G|^2+|P-G/2|^2+\ell|V-G/2|^2 .
$$
Indeed, the auxiliary Gaussian variable gives an extra factor
$K_{(D-1)/2}(x-V)$ in the mixed product and $K_{(D-1)/2}(G)$
in the $H$ norm, leaving width 1 in the latter integral and the
frequency difference $P-G/2$. This gives the displayed $E$ by
$|P-G/2|^2+|G|^2/4=(|P|^2+|G-P|^2)/2$.

We prove the following two estimates below, uniformly in $p\in\mathbb R^n$.
$$
 \sum_{|X_i-p|^2\le.45} K_C(X_i-p)\le 1+e^{-.009m},\qquad
 \sum_{|X_i-p|^2\ge.25} K_\kappa(X_i-p)
 \le (h/\kappa)^m e^{-10^{-6}m}. \tag{1}
$$
In the short part $|G|^2\le.45$ average the exponentials on $P$ and
$G-P$ arithmetically, and exchange rows so that only $K_1(P)$ remains.
For fixed $i,j$, the truncated $K_C(G)$ on $k,l$ has row and column
sums at most $1+e^{-.009m}$ by (1). By the Schur test this part is at
most
$$
 (1+e^{-.009m})r^\top A_1 r\le
 2M^2 (1+e^{-.009m})(1+\ell^m)\ell^{-m}\|u\|_4^4,
 \qquad r_i^2=|u_i|^2\sum_k |u_k|^2 K_\ell(X_i-X_k).
$$

For $|G|^2>.45$ use the arithmetic mean of $|u_j u_k|^2$ and
$|u_i u_l|^2$, keeping the former by row exchange. Put
$$
 R_l=G-(P+\ell V)/(2\kappa),\qquad
 U=|P|^2+\ell|V|^2-|P+\ell V|^2/(4\kappa).
$$
Thus $E=U+\kappa |R_l|^2$. Under the half-turn
$(i,j,k,l)\mapsto(l,k,j,i)$, the weight $|u_j u_k|^2$, $G$ and $E$
are unchanged, while $P,V$ become $G-P,G-V$. The transformed residual
$R_i$ therefore satisfies
$$
 (R_i+R_l)/2=(h/\kappa) G.
$$
Since $\kappa/h=(1+\ell^2)/(1-\ell)\le 1.3$ and $.45>1.3^2/4$,
at least one squared residual exceeds $.25$. Pay a factor two to
retain $|R_l|^2\ge.25$ and drop the restriction on $G$. Then $R_l$
is a translate of $X_l$ for fixed $i,j,k$, so (1) applies.

In path differences $X_j-X_i,X_i-X_k$ the matrix $S$ of $U$ is
positive, $S\preceq\operatorname{diag}(1,\ell)\preceq I$ and
$\det S=\ell h/\kappa$. Thus with $w_j=|u_j|^2$ the [path
estimate](../a14/duplicate.md#two-tools) gives
$$
 \sum_{ijk}w_j w_k e^{-mU}\le4M^2 (\ell h/\kappa)^{-m}\|w\|_2^2 .
$$
Indeed averaging the product of two unit Gaussian kernels times
the linear exponential with shift $(I-S)^{1/2}g$ gives the left
kernel. The vector $g$ consists of two standard Gaussian vectors
of densities $e^{-\pi\|x\|^2}$ in ordinary coordinates. Completing
the squares and using the translated unit Gaussian bound $2M$
twice between endpoints $w$ leaves the expectation of
$\exp(\pi\|(I-S)^{1/2}g\|^2)$, equal to $(\det S)^{-m}$.
Translation is allowed by Gaussian positivity on two copies.

The long part consequently costs at most
$8M^2 e^{-10^{-6}m}\ell^{-m}\|u\|_4^4$. Adding the short estimate
gives $\|H\|^2\le 8 M^2\ell^{-m}\|u\|_4^4$ using $\ell\le1/5$.
Cauchy–Schwarz and $2a\ell=|z-i|^2$ give the theorem in $4\to4$.
Since $A_z^*=\overline{A_z}$, bounding the spectral radius of
$A_z^* A_z$ by its $4\to4$ norm proves the stated $2\to2$ version.

## Nine finite spherical codes

Use the [finite three-row argument](../a26/three.md#1-spherical-code-inequality),
with either one or three rows. The [exact rational checks](check.py)
give the following upper bounds for the size of a code on $S^{2m}$
at cosine $s=1-.6366197/(2R)$.
$$
 \#\mathrm{code}\le e^{m(1+\log R+\delta)}.
$$

| $R$ | $\delta$ | rows |
|---:|---:|---:|
| .337 | .11214 | 1 |
| .40 | .04755 | 1 |
| .52 | .00973 | 1 |
| .65 | .002376 | 1 |
| .72 | .000479 | 3 |
| .75 | .000328 | 3 |
| .76 | .000289 | 3 |
| .764 | .000275 | 3 |
| .766 | .0002675 | 3 |

The tuples $a,b$ for each radius are given explicitly in the script.
With $N=2m+1$ take $\mu_i=\lfloor b_i N\rfloor$ and let $\lambda_i$
independently range through the last $10^5$ degrees up to
$\lfloor a_iN\rfloor$. For $r$ rows the tensor product has the $2r$
neighbors and the extra weight with a box in row $r+1$. The last
eigenvalue $-r$ replaces $-3$ in the compression proof. Thus the
normalized spectra used in the residue products are
$(a,-1-a,0)$ and $(b,-1-b)$ with every absolute difference perturbed
outward by $10^{-14}$, using $(2\cdot10^5+10)/N<10^{-14}$.
The product sine vector gives a Rayleigh quotient $>s+10^{-9}$
by the directed lower bounds on the residues. For one row this is
also exactly the Gegenbauer edge formula of
[Astra 26](../a26/README.md#4-one-row-cap-estimate) before the outward
errors. All row gaps exceed $10^{-14}N-10^5-1$, and $b_i>2b_{i+1}+10^{-14}$.
The dimension argument there for three rows still works at the smallest
$b_i$ in our table since $b_i-1/N>5\cdot10^{-7}$ and
$H'(5\cdot10^{-7})=\log(2000001)<15$. The total prefactor
$10^{80}N^3$ costs less than $e^{10^{-9}m}$ and the script verifies
$2\sum_i(H(a_i)-H(b_i))+10^{-9}<1+\log R+\delta$.

## Radial estimates

Let $\sigma=.6366195/.6366197$, and let $N_p(y)$ count points
at squared scaled radius at most $y$ about $p$. Hemisphere lift gives
$N_p(\sigma R)\le e^{m(1+\log R+\delta)}$ at each tabulated $R$.
Cap averaging therefore gives
$$
 N_p(y)\le4m e^{m(1+\delta)}(y/\sigma)^m\qquad(y\ge\sigma R).
$$
Indeed on the lifted sphere of squared radius $y$, each point belongs
to a random cap of cosine threshold $d=\sqrt{1-\sigma R/y}$ with
probability at least $\frac12\int_d^1 t(1-t^2)^{m-1}dt=(\sigma R/y)^m/(4m)$.
The cap lies in a ball of squared radius $\sigma R$ which projects to
such a ball in the original space.

For any $c>0$, summing $K_c$ on radii in $[x,y]$ costs at most
$$
 e^{-mcy}N_p(y)+\int_x^y mc e^{-mcv}N_p(v)\,dv .
$$
In particular on $[\sigma R,\sigma R']$ with $c\sigma R'<1$ the
cap estimate yields at most
$$
 4m(1+m)\exp\{m(1+\delta+\log R'-c\sigma R')\}. \tag{2}
$$
For $R'=\infty$ integrate from zero to infinity using the cap majorant
in the integral only, obtaining
$4m(2m+2)(c\sigma)^{-m} e^{m\delta}$ by
$\int_0^\infty m e^{m(1+\log y-y)}dy\le2m+2$.
The derivative of the exponent divided by $m$ is at most $-1/2$
for $y\ge2$.

For the short estimate use $c=.7\le C$. At radius squared $\le.15$
there is at most one center. From $.15$ to $.337\sigma$ use the
first code directly at the upper endpoint and evaluate $K_c$ at
the lower. Apply (2) to successive radii $.337,.4,.451$ using the
first two codes. The three exponents are below $-.01$ and
$.451\sigma>.45$.

For the long estimate, $\kappa$ increases and $\kappa/h$ decreases
with $D$. At $D=2.40056$ the script verifies
$\kappa>k=1.30025846$ and $\kappa/h<L=1.2999085$, with
$\log(k\sigma/L)>.0002687$. Use $c=k$. From $.25$ to
$.337\sigma$ the first code gives an exponent below $-\log L-.01$.
On consecutive tabulated intervals put $I(x)=x-1-\log x$.
Since $k\sigma R'\le kR'<1$ the script checks
$$
 \delta-I(k\sigma R')\le\delta-I(kR')<.0002676.
$$
This bounds (2) by $4m(1+m)(k\sigma)^{-m}e^{.0002676m}$.
The last code to infinity gives the same exponent as
$\delta=.0002675$. In both estimates total prefactors are
below $200m^2<e^{10^{-7}m}$, yielding (1).

Run the directed checks from the root with

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 10 venv/bin/python -B sprint/a38/check.py
~~~

The log routine reduces to $[1,2]$, then sums the first 22 terms
of $2\operatorname{atanh}((x-1)/(x+1))$ with an explicit tail.
Square roots are rounded down by integer square root.
[Search](search.py) is optional and is excluded from verification.

## Moduli above one and the exact ray

For $z=a+ib$, $a,b>0$, $D=b/a\ge2.40056$, the same argument gives
$$
 [2(\rho-b)]^{m/2}\|A_z\|_{2\to2}\le 2 M^{3/4}
 \qquad(1\le\rho=|z|\le D).
$$
Use the unit-circle shear at $z/\rho$ on positions $\sqrt\rho X_i$
with free width $p=\rho$. In the original coordinates the parameters
on $P$ and $V$ are now $1,L=\rho\ell$ respectively, with
$L\le D\ell<1/2$. Replace
$$
 C=(2\rho D-\rho^2-1)/4,\qquad
 h=\rho(2D-\rho+\ell)/4,\qquad
 \kappa=h+(1+L)/4 .
$$
Each is nondecreasing in $\rho$. Also
$$
 \kappa/h-1=\frac{1/\rho+\ell}{2D-\rho+\ell}
 \le \frac{1+\ell}{2D-1+\ell},
$$
since $(\rho-1)(2D-1+\ell-\rho(1+\ell))\ge0$.
Hence (1) is unchanged. The proof with $L$ in place of $\ell$ in
the four-point form gives $\|H\|^2\le8M^2 (\rho L)^{-m}\|u\|_4^4$
after including the overlap factor $p^{-m}$. The mixed product now
has factor $(2a/\rho)^m$ and the $F$ estimate still uses $\ell^{-m}$
since $A_{\rho/\ell}$ has norm at most $2M$. Thus the result follows
from $2a\ell=2(\rho-b)$.

On the [midline](../a14/slit.md#the-unit-circle) write
$x=(Y+e^{-\pi Y}/2)/(1-2Ye^{-\pi Y})$. At $Y_0=2.49543$ the
rational checks give $x-1/(4x)>2.40056$ and
$(2/\pi)(1-2e^{-2\pi Y_0})>.6366195$.
The derivative numerator $1-(\pi/2+2\pi Y^2)e^{-\pi Y}+e^{-2\pi Y}$
is positive thereafter, so the operator threshold suffices on the
full ray. This checks only the packet hypothesis of a contour proof.

[The independent radial calculation of Astra 33](../a33/radial.md)
also uses opposite corners, at threshold $2.40058$.
