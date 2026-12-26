"""Induced subgraph test for up to three ambient half-grid blocks in 15D.

Only the Python standard library is needed. See general.md for the state
invariant, connected graph test, and treatment of initial quarter residuals.
"""
from functools import lru_cache
from itertools import combinations_with_replacement, product


# A live block is (a, u, r, b, e), with a the original number of A labels,
# u and r the current counts of matching and mismatching A labels, b the
# current outsider count, and e the original block's doubled loss budget.
def start_options():
    choices = []
    for r in range(1,9):
        for b in range(2,10-r):
            choices.append((r*b,(9-b,9-b-r,r,b)))
    return sorted(choices)


def reduce_count(block,j):
    counts = list(block)
    counts[j+1] -= 1
    return tuple(counts)


@lru_cache(None)
def children(blocks,designated=-1,kind=-1):
    """Delete one vertex. Its type is fixed in at most one block."""
    choices = []
    for i,block in enumerate(blocks):
        choices.append([reduce_count(block,j) for j in range(3)
                        if block[j+1] and (i!=designated or j==kind)])
    # Once r or b is zero the block is handled with the ordinary columns.
    return {tuple(sorted(b for b in ordered if b[2]*b[3]>0))
            for ordered in product(*choices)}


@lru_cache(None)
def disconnections(block,missing):
    """Possible witnesses to a disconnected graph in one A coordinate.

    Groups 0,1 are the two U bit classes, 2,3 the two R bit classes,
    and group 4 consists of all outsiders. Each vector returned lists
    the largest forced missing degree per type U,R,outsiders.
    """
    a,u,r,b,energy = block
    n = u+r+b
    edges = [(0,1),(0,3),(1,2),(2,3),(0,4),(1,4)]
    out = set()
    for x,y in product(range(u+1),range(r+1)):
        if 2*(x+y)>u+r:
            continue
        imbalance = max(a%2,2*(u+r-x-y)-a)
        if imbalance**2-a%2>4*energy:
            continue
        groups = (x,u-x,y,r-y,b)
        for side in product(*(range(d+1) for d in groups)):
            if not 0<sum(side)<=n//2:
                continue
            rest = [d-s for d,s in zip(groups,side)]
            count = sum(side[i]*rest[j]+side[j]*rest[i] for i,j in edges)
            if count>missing:
                continue
            degrees = [-1]*3
            for half,other in ((side,rest),(rest,side)):
                for i,c in enumerate(half):
                    if c:
                        degree = sum(other[h] for p in edges if i in p
                                     for h in p if h!=i)
                        degrees[i//2] = max(degrees[i//2],degree)
            out.add(tuple(degrees))
    return out


@lru_cache(None)
def verify(n,missing,energy,blocks):
    """If a required graph condition fails, pass to a smaller vertex set."""
    if n<6 or missing>n-3:
        return False

    def delete(i,j,degree):
        return all(verify(n-1,missing-degree,energy,bs)
                   for bs in children(blocks,i,j))

    # Ordinary columns and the columns of retired blocks.
    free = energy-sum(block[4] for block in blocks)
    assert free>=0 and all(sum(b[1:4])==n for b in blocks)
    largest = max(m for m in range(1,n+1)
                  if max(1,m-4)*max(0,m-5)<=free)
    if n-largest<=missing:
        if n==largest or not delete(-1,-1,n-largest):
            return False

    # A disconnected graph in any live block admits one of these witnesses.
    for i,block in enumerate(blocks):
        for degrees in disconnections(block,missing):
            if not any(d>=0 and delete(i,j,d) for j,d in enumerate(degrees)):
                return False
    return True


def budgets(count,budget):
    for missing in range(budget//2+1):
        energy = budget-2*missing
        for parts in product(range(energy+1),repeat=count):
            if sum(parts)<=energy:
                yield missing,energy,parts


def ordinary(size):
    tested = 0
    for combo in combinations_with_replacement(start_options(),size):
        budget = 12-sum(p for p,b in combo)
        if budget<0:
            continue
        for missing,energy,parts in budgets(size,budget):
            blocks = tuple(sorted(b+(e,) for (_,b),e in zip(combo,parts)))
            assert verify(9,missing,energy,blocks), (missing,energy,blocks)
            tested += 1
    print('Blocks',size,'without quarters',tested)


def quarter(size):
    tested = 0
    for combo in combinations_with_replacement(start_options(),size-1):
        for r in range(1,5):
            for u,v in product(range(1,r+1),range(1,10-r)):
                p = r*(9-r)-(r-u)*(9-r-v)
                assert p>=8
                budget = 12-p-sum(z for z,b in combo)
                if budget<0:
                    continue
                a = 9-u-v
                for missing,energy,parts in budgets(size,budget):
                    before = tuple(b+(e,) for (_,b),e in zip(combo,parts))
                    # The last budget entry belongs to the quarter block.
                    def drop(block):
                        add = (block+(parts[-1],),) if block[2] else ()
                        return all(verify(8,missing,energy,tuple(sorted(bs+add)))
                                   for bs in children(before))
                    ok = ((u==1 and drop((a,9-r-v,r-u,v))) or
                          (v==1 and drop((a,r-u,9-r-v,u))))
                    assert ok, (r,u,v,missing,energy,parts,before)
                    tested += 1
    print('Blocks',size,'with one quarter block',tested)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so assertions are active')
    for count in (2,3):
        ordinary(count)
        quarter(count)
    print('Distinct graph states',verify.cache_info().currsize)
    print('Verified')

