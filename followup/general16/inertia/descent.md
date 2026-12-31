# Closing the first-shell deficit by moving a frequency inward

02:42 UTC. The [saturation argument](continuation.md) has a quantitative
version. Let $D=4320-M$ under visibility limited to the integer shells
from 2 through 8 at the low end.

1. For the degree seven polynomial on the eight interpolation nodes
   giving 4320 at coincidence and zero at the other nodes, take the
   corresponding one for the antipode. Its constant coefficient is also
   one and each coefficient is at least $-7$ times the corresponding
   coefficient for coincidence. Thus
   $\sum_{k\in S}m_k(1-\operatorname{Re}(\bar a_k^2 a_{2k}/m_k))\le
   8MD/4320$. The mean squared error for shifting any frequency by
   $2k$ and multiplying by a fixed phase, averaged in $k$ with weights
   $m_k/M$, costs at most $16D/4320$ in the norm on the sites.
2. On any nonempty periodic packing the new test
   $T(\xi)=(64/(5\pi))\widehat K(\xi)-A(\sqrt2\xi)$ has nonnegative
   sum against intensities. Indeed its inverse transform is zero at
   zero and nonnegative beyond distance two by the comparison
   $X/J<1/5$ in the notation of [band reversal](../defect/interpolate/full/even/quad/reverse/reverse.pdf).
   Here $K$ is the [visible spectrum kernel](../visible/visible.pdf),
   with $K(\sqrt{2s})=2\sin^2(\pi s)\int J(y)e^{-\pi s y}\,dy$.
   The entries at integer squared frequencies are $-4320,-120,1,0,\ldots$.
   Hence $D$ is at most the tail sum of $T$ at nonintegral squared
   frequencies. The coefficient $64/(5\pi)$ cancels a leading term.
   The tail decays at exponential rate $\pi\sqrt6$ in radius.
3. Suppose all nonintegral squared frequencies through $R^2$ are
   invisible, and 1 is invisible. This already forces $D$ to be very
   small by Bessel over balls of diameter less than $\sqrt2$. Thus the
   probability measure $m_k/M$ is close to a 7-design in moments.
4. For a nonintegral squared frequency $\xi$ above the cutoff, choose
   $h=2k$ with projection on $\xi/|\xi|$ at least $\beta$.
   Both shifts by $h,2h$ shorten $\xi$ if $\beta R>8$.
   At least one preserves nonintegrality by the second difference.
   Bound $m_\xi$ by the sum of the two lower intensities, restricted
   to nonintegral norms, and the cost of the marked errors in step 1.
   Average over $k$, using the positive amount of mass in the cap by
   the moment bound, and sum over $\xi$ with exponentially decreasing
   weights. The shifted sum is a small fraction of the original tail.
   The marked errors cost an exponentially small multiple of $D$ by
   Bessel on the same small balls. Aim for $D\le cD$, $c<1$.
5. The same descent applied to arbitrary near frequencies might permit
   a quantitative bound on nonintegrality by low-frequency diagnostics.
   Separate the question of getting these from density.

This gives a way to dispense with the saturation assumption by using
more frequencies. It does not impose a period size or a bound on the
number of sites per period.
