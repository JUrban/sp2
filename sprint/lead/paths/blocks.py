from fast import *
from decimal import Decimal, localcontext, ROUND_CEILING
from argparse import ArgumentParser
HERE = Path(__file__).resolve().parent
HEAD=('first','last','k','trial','rows','cost0','cost1','ray0','ray1')


def measures(n,k,ranges,v):
    root,edge=setup(n,k,ranges)
    assert len(root)==len(v) and all(type(z)==int and z>=0 for z in v)
    total=2*sum(w*v[i]*v[j] for (i,j),w in edge.items())
    norm=sum(z*z for z in v)
    assert total>0 and norm>0
    M=sum(x*z for x,z in zip(root,v))
    rank=A.bin_uiui(n+k-4,k)*(2*k+n-3)/(n-3)
    assert rank>0 and M>0
    return (M*M/(norm*rank)).log(),(A(total)/(norm<<60)).log()


def compute(lo,hi,k,trial,ranges):
    ctx.prec=120
    assert 8<=lo<hi
    v=propose(Fraction(trial),*setup((lo+hi)//2,k,ranges))
    a,q=measures(lo,k,ranges,v)
    b,r=measures(hi,k,ranges,v)
    return a,b,q,r


def witness(lo,hi,k,trial,ranges):
    trial=str(trial)
    a,b,q,r=compute(lo,hi,k,trial,ranges)
    return dict(zip(HEAD,[lo,hi,k,trial,'|'.join(f'{j}:{x}:{y}' for j,x,y in ranges),
                      *(f'{float(u)+1e-6:.9f}' for u in (a,b)),
                      *(f'{float(u)-1e-10:.13f}' for u in (q,r))]))


def unpack(row):
    lo,hi,k=(int(row[c]) for c in HEAD[:3])
    ranges=[tuple(map(int,t.split(':'))) for t in row['rows'].split('|')]
    return lo,hi,k,row['trial'],ranges


def bounds(row,check=True):
    ctx.prec=120
    lo,hi,k,trial,ranges=unpack(row)
    a,b,q,r=(A(row[c]) for c in HEAD[5:])
    if check:
        a0,b0,q0,r0=compute(lo,hi,k,trial,ranges)
        assert a0<a and b0<b and q0>q and r0>r, lo
    L=max(j+y+4 for j,_,y in ranges)
    assert lo>=2000 and 4*L<=lo-5
    scale=(A(hi-5)/(lo-5)).log()
    left,right=A(lo-5).sqrt()*q.exp(),A(hi-5).sqrt()*r.exp()
    for n in range(lo,hi+1):
        t=(A(n-5)/(lo-5)).log()/scale
        cost=(1-t)*a+t*b
        lam=((1-t)*left+t*right)/A(n-5).sqrt()
        s=lam-(1-lam)*2/n
        assert A(1)/2<s<1
        yield n,(A(n)/2+1)*cost.exp()*((1-s)/2)**(A(n)/2)/A("1.885")


def output(x):
    with localcontext() as c:
        c.prec=14
        c.rounding=ROUND_CEILING
        y=+Decimal((x*(1+A('1e-16'))).str(23,radius=False))
    result=f'{y:.13E}'
    assert 0<x<A(result)
    return result


def stream(path,check=True):
    previous=None
    with path.open() as f:
        for i,row in enumerate(csv.DictReader(f)):
            for n,x in bounds(row,check):
                assert previous is None or n==previous+1
                yield n,output(x)
                previous=n
            if (i+1)%100==0 and check:
                print('checked through',n,flush=True)


def main():
    parser=ArgumentParser()
    parser.add_argument('file',nargs='?',type=Path,default=HERE/'blocks.csv')
    parser.add_argument('--save',type=Path)
    args=parser.parse_args()
    table=dict(stream(args.file))
    if args.save:
        with args.save.open('w') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow(['dimension','upper'])
            w.writerows(table.items())
    print('PASS',min(table),max(table),len(table),'dimensions')
    for n in (2900,3000,3500,4096,8192,10000,16384,22000,32768,65536):
        if n in table:print(n,table[n])
if __name__=='__main__':main()
