# An exact scalar Fourier weight using the two contact inequalities

Use the [notation of the plan](plan.md), $8\mathbb Z^{16}$ periods, $a=2/5$, $d=193/200$, $X=6144$. Use the promised values at zero and the four contact types. At a doubled axis put $867/10$, at a signed plane $4149/50$, at a signed six-set $12$ (each six-set in the Hamming code). Put $-7/640$ at each signed seven doubled entries on a hyperplane minus a point. These are weights per lattice vector, summed if they agree modulo eight. Add the following differences of probability distributions.

1. With total weight 240 use a uniform signed doubled axis minus the law after adding a four on each of the other three positions in a uniform affine plane through the axis.
2. With total weight 3760 use a uniform signed six-set minus the law after tripling one uniformly chosen entry.

The added positive terms lie at forbidden separations, the negative terms at allowed nonzero separations. The total is $128X$. To evaluate the Fourier sum at angles $\pi h_j/4$, let $U$ record odd $h_j$ and $K$ record $h_j\equiv2\bmod4$. The [integer check](test.cc) and [output](test.log) give the following bounds.

* For empty $U$ the value is zero or at least four. Zeros require $K$ in the extended Hamming code.
* For $|U|\ge5$ it is at least $5/4$.
* Otherwise it is at least $-147$. All negative values occur on the 18 types of pairs $(U,K)$ listed by representatives in the log. The last two columns encode the least value $(a+b\sqrt2)/134400$ for that representative.

For the first difference, the product of the three fourth powers is minus one exactly when an odd number of those positions lie in $U$. Only axes off $U$ matter. There are $32\cdot35$ signed choices with a plane. This gives the coefficient $240/1120=3/14$ in the calculation. For the other difference, replacing a single entry by a triple changes its cosine factor by a minus sign exactly on $U$, unless both values are zero. This gives $3760/(3\cdot28672)=235/5376$ times the intersection size for the coefficient on signed six-sets. The remaining factors on single positions are signed $2,\sqrt2$ or zero after summing signs. The code at the end of the file marks all $3^{16}$ disjoint pairs, using three affine permutations. For each representative it applies the binary Walsh transform over eleven free bits of the Hamming code. Thus these are tests in the ring $\mathbb Z[\sqrt2]$ after multiplying by 134400.

If each fiber over a point modulo four, written as sixteen lift bits, has uniform projections on every four positions, then all Fourier coefficients of the occupation at $1\le |U|\le4$ vanish. The ordinary Fourier sum of squares now gives the bound $2^{36}$, attained by the four-step example. Equality excludes **all** frequencies with nonempty $U$, forcing every four-step translation as a period.

Run in this directory with assertions enabled.

~~~sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra -pedantic test.cc -o /tmp/columns-test
/tmp/columns-test | diff -u test.log -
~~~
