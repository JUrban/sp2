# Determinant eight

December 31 at 22:41 UTC. Remaining case of [the quarter reduction](reduction.md). Divide all masses by $\sqrt2$, so the three cost scales are $1,1,1/2$. Suppose total mass in these units is at least $M=11.3$, which is less than $15.99/\sqrt2$. All ranks $n,m,h$ are at most seven because the polar forms have rank 14. Use the actual linear ranks on the accepted labels. The final lattice $L$ has determinant eight. Write
$$
      K=\max\{n+m+h,3n-1,n+2m-1\}.
$$
By the [rank bound](count.md), the character group $G$ on $L$ has order at least $2^K$. The accepted mass $A$ is at most $64\eta_3(K)$ and at most eight, by the [root bound](../../half/half.pdf) giving occupied fraction at most $1/8$.

## Product with a single accepted class

Identify labels with identical conflict lists. By the class argument of the [two-grid proof](../third/selections.pdf), the mass of any accepted class times the total incompatible mass is at most $1/4$ at the top. The characteristic shift is in the polar radical with quadratic value zero, so it vanishes in the quotient by the kernel on the radical. Take the span including this shift after translating a site to zero.

At the middle and inner steps the same product is at most $1/2$ times the squared cost scale for positive rank, and at most the squared scale for rank zero. Project to the quotient of the actual label span by the whole polar radical. At the inner step use the quadratic form on the extra-bit space given by $q(c,a)=Q_G(c)+a$. All shifts disappear. Though projection can now identify classes, it separates the neighbors of any one class. If two projected differences to incompatible classes agree, their difference is in the radical and has value zero by polarization, so they have identical lists. Thus the product of two conflicting class masses, divided by the squared scale, is at most $2^{-s_C-s_D}$, where $s_C$ counts the rank of the projected differences toward the neighbors of $C$. Indeed every class has at most $2^{k_i-s_C}$ labels per adjacent projected difference from label $i$ of $C$, since label differences used in $k_i$ distinguish its individual neighbors. The shift and omitted coordinate lie in the polar radical. If $C$ is accepted and $s_D=0$, the classes are complementary on the entire list since they have the same projection but conflict. Then $D$ sees every acceptance. All accepted projections must coincide, so the accepted rank is zero. At positive rank every $s_D\ge1$ and there are at most $2^{s_C}$ terms, proving the bound.

## Cheap prices

At either of the first two steps use $r=n,m$, respectively. Let $F$ be any lower bound on accepted mass, let $\alpha=1/4,1/2$ respectively ($1$ in the middle if $m=0$), and let $\gamma=1/4,1/2$ respectively. Without further conditions the debit is at most $r/2+1/2+\gamma$.

Suppose $F>(r+1)/2$ and $F>1$. Let $k$ be the affine rank of **all rejected labels of individual price $1/2$**, with prices computed using the first conflicting acceptance. No such test can see every acceptance, by the $2x$ bound. All have a common accepted zero because an independent sublist has at most $r+1$ entries, each seeing at most $1/2$, and the other tests are linear combinations of that list. Therefore $k\le r$. Some accepted class avoiding all these tests has mass at least $(F-k/2)/2^{r-k}$. In all groups at most $k$ representatives can be cheap by triangularity. The same holds for any sublist because first assignments and individual prices are unchanged. Hence the debit is at most
$$
 D(r,k,F)=\min\left\{
       k/2+(r+1-k)/4+\gamma,\quad
       k/2+(r-k)/4+\alpha\,2^{r-k}/(F-k/2)
          \right\}.
$$
The second bound takes the labels compatible with the specified accepted class and uses the product bound for the rest. Use the worst over $k$ and iterate starting with crude debits for the top and middle to improve the accepted lower bounds $F$.

## Remaining checks

With $A\le8$ and all the inner price bounds as in the reduction, the preliminary calculation leaves only $(n,m)=(3,3),(3,4),(4,4)$.

* At $(3,3)$ only $h=1,2$ remain. Apply the class product at the inner step with a heaviest class. Use sorted padded prices only on the compatible sublist, at most $h$ slots. Charge the ordinary rate $1/(8x_i)$ and the reverse price $x_i/2$. Hence the bound at prefix $i$ becomes $\sum_{j\le i}x_j/2+64\cdot 2^{-i}\eta_3(K-i)$. Pay the product bound $1/8$ divided by the largest lower bound $(A_*-\sum_{j\le i}x_j/2)/2^{h-i}$ on the heaviest class. Here $A_*$ is a lower bound from both outer debits and the crude inner debit $h/4+1/2$.
* At $(3,4),(4,4)$ use the rank $k$ of cheap top tests. If $k\le n-2$, reduce the range in the top comparison. Otherwise, if
$$
            A>1/2+32\eta_3(K-1),
$$
every cheap top test from a site $t$ has $4t\in L^*$. Indeed its avoidance on $L$ prescribes $4t\bmod L^*$, a character of order at most two, and we would exceed the index-two bound if it was nontrivial. Moreover every linear dependence of the top linear parts on $Y$ gives a dependence of these quadruples modulo $L^*$, since it vanishes on $Z$ and otherwise again gives a nontrivial prescription on $L$. Consequently $\dim 4G\le n-k\le1$. The group contains at most one cyclic factor of order eight, so the accepted mass is at most $64(9/16)\eta_2(K-3)$. Use the maximum of this and the displayed threshold as an additional cap.
