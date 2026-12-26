"""Verification of common-axis cut inequalities by exact circle triangulation."""
from check_block import CUTS, I, RELABEL, np, profile, certificates, weight_bank
from check_line14 import circle_mesh, scalar_check, surplus, two_cuts, split
from itertools import permutations
DIH = np.array([p for a,p in zip(permutations(range(5)),RELABEL)
                if (a[1]-a[0])%5 in (1,4) and all((a[i]-a[i-1])%5==(a[1]-a[0])%5 for i in range(5))])
assert len(DIH)==10
UNIT = 21**np.arange(10,dtype=I)


def orbit(d):
    # Simultaneously relabel the five phases by a cyclic shift or reversal.
    keys = np.column_stack([d[:,p]@UNIT for p in DIH])
    action = keys.argmax(axis=1)
    ids = keys.max(axis=1)
    chosen, where, inv = np.unique(ids, return_index=True, return_inverse=True)
    rep = d[where[:,None],DIH[action[where]]]
    assert np.array_equal(rep@UNIT,chosen)
    assert np.array_equal(rep[inv],d[np.arange(len(d))[:,None],DIH[action]])
    return rep, inv, DIH[action]


def get_mask(orb, w, targets, f):
    rep, inv, perm = orb
    # The bank is invariant under every permutation of the five labels.
    cuts = np.zeros((len(rep),10),dtype=bool)
    for start in range(0,len(rep),768):
        z = f[rep[start:start+768]] @ w.T
        for j,t in enumerate(targets):
            cuts[start:start+len(z),j] = (z<=t).all(axis=1)
    return (cuts[inv].astype(I) << perm).sum(axis=1)


def simplify(d,s):
    if len(s)==0:return s
    # Deduplicate simultaneous relabelings, allowing vertex reordering.
    keys = np.sort((d@UNIT)[s],axis=1)
    for p in DIH:
        other = np.sort((d[:,p]@UNIT)[s],axis=1)
        ix=(other<keys)
        different=(other!=keys)
        better=ix[np.arange(len(s)),different.argmax(axis=1)]
        keys[better]=other[better]
    return s[np.unique(keys,axis=0,return_index=True)[1]]


def check_circle(index,f,gamma,w,d,s,orb,loss,scale):
    targets=10000*CUTS@w.T
    mask=get_mask(orb,w,targets,f)
    unresolved=s[np.bitwise_and.reduce(mask[s],axis=1)==0]
    print('Common',index,'gamma',gamma,'unresolved',len(unresolved),flush=True)
    if gamma is not None:
        gap=loss[unresolved].min(axis=1)
        unresolved=unresolved[1000*gap<(10*gamma+4)*scale]
    print('after loss',len(unresolved),flush=True)
    tests=simplify(d,unresolved)
    print('orbits',len(tests),flush=True)
    halves = 0
    for ids in tests:
        values = f[d[ids]] @ w.T
        if not two_cuts(values,targets):
            assert split(values,targets), (ids,d[ids])
            halves += 1
    print("Verified",len(tests),"of which split",halves,flush=True)


def run():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    d,s = circle_mesh()
    orb = orbit(d)
    l,scale = surplus(d)
    for i,cut in [(0,20),(0,50),(3,None)]:
        w = weight_bank(certificates(i))
        f = profile(i)
        if i==0 and cut==50:
            f[15]=5850
            f[16]=7210
            scalar_check(380,807,f)
        if i==3:
            f[15]=5850
            f[16]=6975
            scalar_check(350,822,f)
        assert np.all(f<=profile(i))
        check_circle(i,f,cut,w,d,s,orb,l,scale)


if __name__ == "__main__":
    run()
