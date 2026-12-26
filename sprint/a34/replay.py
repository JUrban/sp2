"""Reproduce the sample results from the two radial theorems."""
import json
from pathlib import Path
from radial import bound, A, ctx
from fast import setup, propose
from blocks import output
from fractions import Fraction


def trial_bound(n,k,ranges,shift):
    # This check needs no approximate Perron vector.
    assert n>=1000 and 3*max(j+y+1 for j,_,y in ranges)<=n-4
    ctx.prec=160
    root,edge=setup(n,k,ranges)
    v=propose(Fraction(shift),root,edge)
    assert len(root)==len(v) and all(type(z)==int and z>=0 for z in v)
    total=2*sum(w*v[i]*v[j] for (i,j),w in edge.items())
    norm=sum(z*z for z in v)
    assert total>0 and norm>0
    M=sum(x*z for x,z in zip(root,v))
    rank=A.bin_uiui(n+k-4,k)*(2*k+n-3)/(n-3)
    assert rank>0 and M>0
    P=M**2/(norm*rank)
    lam=A(total)/(norm<<60)
    s=lam-(1-lam)*2/n
    assert 0<lam<1
    return (P*(n+2)*25/94)*((1-s)/2)**(A(n)/2)


def main():
    print('n perron_upper arbitrary_upper trial_shift')
    with Path(__file__).with_name("sample.jsonl").open() as f:
        for line in f:
            n,k,ranges=json.loads(line)
            # The shift column is part of the untrusted trial-vector search.
            perron=bound(n,k,ranges)
            root,edge=setup(n,k,ranges)
            from radial import propose as eigenvector
            v=eigenvector(len(root),edge)
            total=2*sum(w*v[i]*v[j] for (i,j),w in edge.items())
            norm=sum(z*z for z in v)
            lam=total/(norm<<60)
            shift=str(round(lam-2.8*(1-lam)/n,13))
            val=trial_bound(n,k,ranges,shift)
            print(n,output(perron),output(val),shift)


if __name__=="__main__":
    main()
