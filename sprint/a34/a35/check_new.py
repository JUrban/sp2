"""Independent scalar checks of the updated interpolation and comparison."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import csv
import json
from flint import arb as A,ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec=220
HERE=Path(__file__).resolve().parents[2]/"a35"


def read(path):
    with path.open() as f:
        return {int(r['dimension']): r for r in csv.DictReader(f)}


def ratio(top,bot):
    # Cancel exponents before constructing rational numbers.
    x,i=top.upper().split('E')
    y,j=bot.upper().split('E')
    return Q(x)/Q(y)*Q(10)**(int(i)-int(j))


def verify(row):
    lo,hi=row['lo'],row['hi']
    k,m=row['args'][1:3]
    assert 0<k and m>=0
    L,H=lo-7,hi-7
    M=Q(row['proof'][-1][-1])*L**2
    gamma=(L-2*M)/(L+2*M)
    assert k>=2 and 0<2*M<L
    assert M/(L+M)<gamma
    assert (2*M+1)/(L+2*M+1)-M/(2*(H+M))<gamma
    if not m:return
    (cl,ch),(dl,dh),(a,_),(b,_),(u,U),(v,V),(e,E),_=(
        (A(x),A(y)) for x,y in row["proof"])
    D=A(row['D'])
    T=row['T']
    for n in range(lo,hi+1):
        alpha=A(n-lo)/(hi-lo)
        beta=(A(n-7).log()-A(L).log())/(A(H).log()-A(L).log())
        # No interval maximum over correlated boxes. Evaluate lower and
        # upper endpoints separately, using exact monotonicity on each term.
        logP=(1-beta)*ch+beta*dh
        chord=(1-beta)*a*(A(L)/(n-7)).sqrt()+beta*b*(A(H)/(n-7)).sqrt()
        affine=(1-E)*((1-alpha)*a+alpha*b)
        low=chord if chord>affine else affine
        s_min=(1-E)*((1-alpha)*u+alpha*v)
        s_max=(1-e)*((1-alpha)*U+alpha*V)
        assert 0<s_min<s_max<low<1
        z=A(n)/(n-1)
        logmult=A(2).log()-D*z/2-2*(1-(1+T*z)*(-T*z).exp()).log()
        estimate=logP+logmult+(A(n)/2+1)*(1-s_min).log()-A(n)/2*A(2).log()-(low-s_max).log()
        yield n,estimate,chord>affine


if __name__=="__main__":
    table=read(HERE/'results.csv')
    prior=read(HERE/'../lead/paths/results.csv')
    assert set(table)==set(range(3000,65537))
    print("counts",Counter(r['source'] for r in table.values()))
    quotients=[(ratio(prior[n]['upper'],r['upper']),n) for n,r in table.items()]
    assert min(quotients)[0]>Q(44,25)
    for op in (min,max):
        q,n=op(quotients)
        print(op.__name__,n,float(q))
    rows=[json.loads(line) for line in (HERE/'radial_blocks.jsonl').read_text().splitlines()]
    used=total=chords=0
    for row in rows:
        for n,b,better in verify(row):
            total+=1
            if better:chords+=1
            if table[n]['source']=='radial_blocks':
                used+=1
                assert b<A(table[n]['upper']).log(),n
    print(len(rows),"radial blocks passed cap inequalities")
    print(total,"three-row scalar bounds,",chords,"strict chord choices,",used,"corresponding selected CSV rows checked")
