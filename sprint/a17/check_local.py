"""Small integer induction for the cut lemma in perturbations.md."""
from math import comb


def reachable(r, length):
    n0 = 2*r + 1
    budget = (length*r*(r+1) - 8*comb(n0, 2))//2
    ratio = 2*r-1
    seen = set()

    def visit(k, u):
        if (k, u) in seen:
            return
        seen.add((k, u))
        assert k <= r and u < comb(r+1, 2) - budget
        n = n0-k
        for m in range(1, n//2+1):
            missing = budget-r*k+comb(k, 2)+u-comb(max(0, r+1-k-m), 2)
            if missing < 0:
                continue
            for a in range(m+1):
                for b in range(n-m+1):
                    if not 1 <= a+b <= n//2:
                        continue
                    d = a*(n-m-b) + b*(m-a)
                    same = a*(m-a) + b*(n-m-b)
                    if a+b == 1:
                        charge = 0
                    else:
                        if 0 in (a, b, m-a, n-m-b):
                            continue
                        charge = min(d, (same-1)//ratio)
                    if charge >= max(0, d-missing):
                        visit(k+a+b, u+charge)

    visit(0, 0)
    print("Length", length, "budget", budget, "states", sorted(seen))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    for args in [(2, 14), (4, 15), (8, 16)]:
        reachable(*args)
