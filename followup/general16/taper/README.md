# Quadratic taper for the projection

**For arbitrary packings of unit balls in dimension sixteen the occupied fraction has upper density at most 0.022454809151424.** This improves the [first radial replacement](../radial/README.md). The target $\pi^8/(16\cdot8!)$ is about 0.014708.

Apply the [unrestricted criterion](../../solo16/universal/criterion.md) to this [certificate](claim.json). In the projected term take the square of the positive part of $1-1.684x$ in place of its cube, where $x=(r-1)/(1.61-1)$ and $r$ is squared edge length divided by four. Refit the Gram matrices and the radial function. The criterion requires no change. The new quotient is
\[
  \frac{4635464140876426772190428953}{206435250000000109566107599725}
       < 0.022454809151424.
\]
There are two arithmetic checks, [primary](verify.log) and [secondary](crosscheck.log), using the previous verifier code. Both read the certificate with SHA-256 digest
`c6e80b355febdf0134e6bfb3a79a4c6ac6651d44a587be1560d4e7804dabd36f`.

Follow the [earlier instructions](../../solo16/universal/README.md) for the software dependencies, the pinned verifier and the arithmetic assumptions. From this directory use

~~~sh
cd ../../solo16/universal
python -B weights.py
python -B verify.py --jobs 8 ../../general16/taper/claim.json
python -B crosscheck.py ../../general16/taper/claim.json
~~~

For the optional search see the [saved fit](fit.npz) and [log](fit.log). From this directory the saved data can be exported and compared with

~~~sh
python -B ../../solo16/universal/search/export.py fit fresh.json
cmp fresh.json claim.json
~~~

To start the numerical fit from the earlier samples, use `bash repeat.sh` in this directory. The fitted data can depend on the numerical libraries. Only the checks of the exported certificate are used as evidence for the bound.
