# Kummer rigidity with one tolerance for all periods

Let $X$ be the [eight-site Kummer packing](../../constructions/kummer26/README.md)
with minimum distance $r=\sqrt{32}$. Use physical Euclidean coordinates throughout.

**Theorem 1.** There is an $\epsilon>0$ independent of the index and shape
of a finite supercell with the following property. Move every site and
allow a new basis for the supercell periods. Suppose the new separations
are at least $r$ and the vector of every former contact changes by at most
$\epsilon$ after a common orthogonal transformation. The new volume is
at least the old volume, strictly greater unless the motion is an isometry.
In fact the increase of log volume controls the *mean squared change* of
the contact vectors after an orthogonal transformation, with a uniform
positive coefficient. No bound on accumulated site displacements is required.

The [local theorem](local.md) strengthens the density conclusion to arbitrary
packings with independently oriented approximate patches and vacancies.
It uses no periodicity of the competing packing.

## Results and checks

The [radius-32 Kummer criterion](patch.md) is a concrete version.
At each occupied site label its radius-32 ball by distinct Kummer sites
up to a small positional error and a local isometry. There may be **1023
missing sites within model radius 8.5** and arbitrary omissions outside
that inner radius. No single global orientation, lattice, or choice of
labels is required. Then the sharp upper center density is $2/h$.
Among periodic competitors equality forces an isometric copy of Kummer.
The radii and omission count are explicit. The positive tolerance is
existential throughout this work.

The general method yields local density theorems for specified examples
in **every dimension 2–31**, including many high-density nonlattices.
There is no unrestricted density result here, and no new lower record.
In particular the 11D examples concern historical 72-word models. The
larger 577-site construction lies outside these checks.

| Scope | Proof |
|---|---|
| All finite supercells at once, with movable periods | Theorem 1 on this page |
| Independent local frames, arbitrary omissions, aperiodic competitors | [Theorem 2](local.md) |
| Finite periodic unions, with an equality result for separated parts | [Theorem 3](unions.md) |
| Any periodic model containing one rigid periodic subset | [Theorem 4](decorations.md) |
| Explicit patch size in 26D | [Theorem 5](patch.md) |
| Short patch radius for transitive models, including roots in 2–8D | [Theorem 6](lattices.md) |
| Best, Coxeter–Todd, Julin, Hamming–Witt, Barnes–Wall, Bierbrauer–Edel, Vardy and other examples in 9–18D and 25–31D | [Code and layer applications](codes.md) |
| Chen–Hu–Li–Wang–Wu models in 19–21D | [Antipodes](antipodes.md) |
| Four- and three-translate projections in 20D and 22D, and lattices in 23–24D | [Leech sections](leech.md) |

Use the following commands at the repository root with NumPy, SymPy
and python-flint installed. The binary and hexacode checker needs only the
standard library. Do not disable assertions.

```sh
python constructions/kummer26/verify_supercells.py
python sprint/a10/patch.py
python sprint/a10/codes.py
python sprint/a10/leech.py
python sprint/a10/antipodes.py
```

Recorded outputs are available for the [original Kummer checks](replay.log),
[patch data](patch.log), [codes](codes.log), [Leech sections](leech.log)
and [antipodes](antipodes.log). The numerical inputs for the constructions
and several earlier fixed-cell arguments come from the supplied
workspace. The main new deductions are the uniform and aperiodic
extensions, the recognition and vacancy argument, and the character
elimination and stress checks for the additional models.

## Two properties of the reference framework

Here and below write a general periodic packing as
$X=\{z+x_i:z\in P,1\le i\le m\}$ for a full lattice $P$.
Use one orientation of each contact orbit modulo $P$. The orbit
$e=(i,j,t)$ has vector $s_e=t+x_j-x_i$ from $z+x_i$ to $z+t+x_j$.
There are finitely many orbits. Put
$$
 L_e(A,v)=2s_e\cdot(As_e+v_j-v_i).
$$
We need the following properties.

1. For arbitrary real $A,v_i$, $\sum_e w_e L_e(A,v)=\operatorname{tr} A$
   for fixed strictly positive weights. If all $L_e$ vanish, $A$ is skew
   and the $v_i$ agree.
2. For every nonidentity homomorphism
   $\chi:P\to\mathbb C^\times$, the equations
   $s_e\cdot(\chi(t)u_j-u_i)=0$ force all $u_i\in\mathbb C^n$ to vanish.
   The dot products are bilinear.

Both follow from the previous [finite checks](../../constructions/kummer26/verify_supercells.py).
To replay them from the repository root with NumPy and SymPy installed, run
`python constructions/kummer26/verify_supercells.py`.
See [this replay](replay.log). The following details matter for the extension.

* The 533-dimensional calculation is precisely property 1 modulo rigid
  motions. Subtract an infinitesimal rotation to make $A$ map the horizontal
  subspace into itself with symmetric restriction $B$ and to set the final
  coordinate of $AU$ to zero for the first oblique period $U$. These choices
  use respectively the mixed, horizontal and last-plane parts of the
  rotation. The checker's horizontal metric variable is $2B$. Its two
  oblique displacements are $(A-\widetilde B)U,(A-\widetilde B)V$, where
  $\widetilde B$ extends $B$ by zero. Its motif displacements are
  $(A-\widetilde B)x_i+v_i$ modulo a common translation. The final coordinates
  of displacements are measured in units of $h$. This invertible change
  gives exactly $L_e$ and $\operatorname{tr}A$ for the rows and objective.
  The checked rows span the dual of the quotient by rigid motions and
  have strictly positive stress. Include *all* omitted contact orbits,
  including repeats at distinct motif sites and the odd horizontal contacts,
  by giving them sufficiently small positive weights. Compensate their
  sum on a basis of the checked rows, preserving strict positivity by
  continuity.
* The [character argument](../../constructions/kummer26/README.md) applies
  without assuming finite order. In detail let $H$ be the horizontal lattice,
  $M=4D_{24}$, and $P=H\oplus\mathbb ZU\oplus\mathbb ZV$.
  If $\chi|_H\ne1$, the horizontal contacts not perpendicular to any
  nonzero real vector generate $H$, as shown there using the $4D_{24}$
  roots and odd contacts. Apply this statement to each nonzero real
  or imaginary part of a horizontal component to conclude there are none.
  If $\chi|_M\ne1$, the self contacts at $U$ with horizontal offsets
  $\pm4e_k-4e_1$ kill the penultimate coordinate at all sites, since
  their offset differences generate $M$. The verified within-group
  horizontal differences generate $H$, so one cross group has two different
  phases. Subtraction kills its remaining scalar at the target, and then
  at the source. It propagates by the verified connected graph whose
  final separations are nonzero. If $\chi|_M=1$ the horizontal restriction
  factors through the finite group $H/M$. The 2047 checked nontrivial
  possibilities give two independent split directions per site, killing
  both components. No restriction on the two oblique phases occurs here.
* If $\chi|_H=1$ and $\chi(U)\ne1$, the same self contacts kill the first
  25 components. The checked groups from site 0 to 4 with oblique indices
  $(0,0),(1,0)$ kill the last scalar, which propagates as above. Finally
  if $\chi|_H=1$ and $\chi(U)=1$, rank 182 forces the eight vectors to
  agree. When $\chi(V)\ne1$, rank 26 then kills this common vector.
  These arguments only use that character values are nonzero and that
  two different values have nonzero difference.

## A uniform squared estimate

The proof works for every framework with properties 1 and 2, using only
unitary characters in this section. Write a deformation as
$y(z+x_i)=F(z+x_i)+u_i(z)$, where $u_i$ are periodic modulo any fixed
finite-index sublattice $P'$. Initially assume $F=I+A$ with $A$ symmetric.
Define averages $\langle f\rangle$ over $z\in P/P'$, and put
$$
 d_e(z)=As_e+u_j(z+t)-u_i(z),\quad
 \ell_e(z)=2s_e\cdot d_e(z),\qquad
 D=\sum_e w_e\langle |d_e|^2\rangle,\quad
 E=\sum_e w_e\langle |\ell_e|^2\rangle.
$$
There is a model-dependent $C$ such that
$$
 \|A\|^2+D\le CE. \tag{1}
$$
Use Fourier series on the finite quotient. The constant mode follows
from property 1 by finite-dimensional norm equivalence after removing
a translation. In a nonconstant mode put $q_e=\chi(t)u_j-u_i$, using
$u_i$ for the Fourier coefficients. It suffices to bound
$\sum w_e|q_e|^2$ by a constant times $\sum w_e|2s_e\cdot q_e|^2$.
Away from identity this follows by property 2 and compactness of the
unitary character torus.

Near identity write $\chi(t)=\exp(i k\cdot t)$ with real $k\to0$.
Put $a_i=\exp(-i k\cdot x_i)u_i$ and $b_i=a_i-a_1$.
Normalize $|k|^2|a_1|^2+\sum_i|b_i|^2=1$. Along any subsequence with
$k/|k|\to\nu,\ |k|a_1\to a,\ b_i\to c_i$, one has
$q_e\to i a(\nu\cdot s_e)+c_j-c_i$. Vanishing of every limiting
projection would give $L_e(i a\nu^T,c)=0$. By property 1 over the
complex numbers the rank-at-most-one matrix is skew, hence zero,
and the $c_i$ agree. This contradicts normalization as $c_1=0$.
Compactness thus gives the desired bound. Parseval proves (1).

## Nonlinear conclusion

After the orthogonal transformation from the hypothesis we have
$\max |d_e|\le\epsilon$. Even before taking $A$ symmetric,
the averaged changes control $F-I$ by finite-dimensional linear algebra.
Indeed if they all vanish then property 1 forces $F-I$ skew and the
mean shifts equal, hence $(F-I)s_e=0$ for every $e$. The contact vectors
span by property 1 applied to symmetric matrices. Thus
$\|F-I\|=O(\epsilon)$. Polar decomposition and a further rotation of
size $O(\epsilon)$ make $A$ symmetric with $\max |d_e|\le C_0\epsilon$.

Put $T=\sum w_e\langle|\ell_e|\rangle$. Nonoverlap gives
$\ell_e\ge-|d_e|^2$. The stress gives
$\operatorname{tr}A=\sum w_e\langle\ell_e\rangle\ge T-2D$.
By (1),
$\|A\|^2+D\le 2Cr C_0\epsilon T$. Hence for sufficiently small fixed
$\epsilon$,
$$
 \log\det F\ge\operatorname{tr}A-O(\|A\|^2)\ge T/2\ge D.
$$
This is the change in log volume of every supercell. If $D=0$, (1)
and the same mode argument force $A=0$ and all $u_i(z)$ equal. This
proves Theorem 1, with no numerical claim about the tolerance.
