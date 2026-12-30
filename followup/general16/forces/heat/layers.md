# Allow arbitrary missing points by using layers

08:22 UTC. We should be able to require only that the sites through
distance eight be near a **subset** of an arbitrary packing lattice,
allowed to depend on the center. Indeed on an exact such subset
the four-truncated Voronoi volume is at least 16. Equality forces
a full Barnes–Wall contact star, since each missing contact cuts off
a positive piece. Therefore, for a sufficiently small fixed $\alpha$,
any nearly lattice site either has volume $16+\alpha$ or larger,
or has a star close to Barnes–Wall. All volumes are at least
$16-\epsilon$ with $\epsilon$ made as small as needed. The star
condition at all sites in a fixed large neighborhood should imply
the full fit needed in the strain estimate.

Use a layer argument. Call the sites of volume at least $16+\alpha$
bad. For any deep subset of their complement one has the lower bound
$$
     \sum h_x\ge c\sum b_x-C\sum_{\text{boundary}}b_x,
$$
where $h$ is the excess truncated cell volume and $b$ the sum of
contact stretches. Derive this using the divergence and local
estimates in [strain.md](strain.md). The boundary has bounded width.
Discard all sites within distance $jM$ of the bad set using just
$h\ge-\epsilon$ at the discarded good sites, and the positive fixed
gain at the bad ones. Through any fixed number $K$ of transitions
the total loss can be made smaller than half the bad-site gain by
taking $\epsilon$ small enough, using polynomial growth. Thus if
a positive fraction of the bad-site gain cannot be retained, each
boundary layer must carry $b$ at least a fixed multiple of the
bad-site count plus a fixed multiple of all deeper $b$. Iterating
towards the bad set forces exponential growth in $K$. But the layers
are within distance $KM$ of the bad set, allowing only polynomial
growth. Keep a surface term by summing in cubes.

This should allow arbitrary poor sites with a linear loss per
poor site, and include patches admitting different ambient lattices
and any number of vacancies.
