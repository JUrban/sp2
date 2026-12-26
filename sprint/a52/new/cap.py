"""Independent finite grid and Gegenbauer bound check."""
from spec import I,pi,entropy,log,sq,additional,classic,table

def orthogonal(a,b,N,w,eta):
    # Divide all literal Casimir eigenvalues by N, then vary every difference
    # by eta. This includes moving in either direction of any grid edge.
    r=len(a)
    assert r in (1,2,3) and len(b)==r and a[0]<I('.25')
    assert (2*w+10)/N<eta and b[-1]>I('5e-7')+eta
    for v,z in zip(a,b):
        assert v-z>eta
    for v,z in zip(b,a[1:]):
        assert v-z>eta
    for v,z in zip(b,b[1:]):
        assert v-2*z>eta
    roots=a+[-1-x for x in a]+[I(0)]
    minor=b+[-1-x for x in b]
    def distance(x,y):
        w=x-y if x>y else y-x
        assert w>eta
        return w
    def vertex(i):
        result=I(1)
        for x in minor:
            result*=distance(x,roots[i])-eta
        for j,y in enumerate(roots):
            if i!=j:
                result/=distance(y,roots[i])+eta
        assert result>0
        return result
    return 2*(1-I(5)/w**2)*sum((vertex(i)*vertex(i+r)).sqrt() for i in range(r))

def verify():
    m=I(10**12)
    N=2*m+1
    eps=I('1e-9')
    assert len(table)==44
    assert all(r<s<1 and 0<f<e for (r,e),(s,f) in zip(table,table[1:]))
    assert 1+log(table[0][0])+table[0][1]<I('.00001')
    assert sq(pi)/2<5 and entropy(I('.25'))<1 and log(2000001)<15
    results=[]
    for row in classic:
        R,e=map(I,row)
        u=1-I('.3183')/R
        a=(1/(1-u*u).sqrt()-1)/2+I('3e-8')
        z=a-I('1.6e-8')
        w=30000
        assert 0<z<a<I('.25') and (w+2)/N<a-z
        assert 1+log(w/eps)<m*eps
        bound=2*(1-I(5)/w**2)*(z*(1+z)).sqrt()/(1+2*a)
        results.append((bound-u,1+log(R)+e-2*entropy(a),R))
    w=10000
    assert 3+3*log(w)+72+log(64/eps)<log(10**80)
    assert log(10**80*N**3)<m*eps
    for R,e,row in additional:
        R,e=I(R),I(e)
        r=len(row)//2
        a,b=list(map(I,row[:r])),list(map(I,row[r:]))
        rho=orthogonal(a,b,N,w,I('1.001e-8'))
        cost=2*sum(entropy(v)-entropy(z) for v,z in zip(a,b))
        results.append((rho-1+I('.3183')/R,1+log(R)+e-cost,R))
    for excess,slack,R in results:
        assert excess>eps and slack>eps
    for i,desc in enumerate(('spectral','entropy')):
        for l,h in ((0,len(classic)),(len(classic),len(table))):
            row=min(results[l:h],key=lambda t:t[i].lo)
            print(desc,row[2].display(4),row[i].display(14))

if __name__=='__main__':
    verify()
