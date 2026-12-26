"""Verify global density thresholds and test the single-dimension interface."""
from density import R,ctx,HERE,blocks,individual,scaled,analytic,density,CONTOUR
ctx.prec=220
gamma=((2*R.pi()).log()-1)/2
ln2=R(2).log()


def thresholds():
    targets=[(385,'.55'),(550,'.56'),(865,'.57'),(1788,'.58'),(4150,'.59'),
             (8191,'.595'),(19834,'.599'),(27433,'.60'),(40686,'.601'),
             (69257,'.602'),(156700,'.603'),(1032318,'.604'),
             (1588172,'.6041'),(2915237,'.6042'),(8195000,'.6043'),
             (22927168,'.60435'),(88677152,'.60438')]
    data=individual()
    def rate(n):
        return max(R(h) for i,h in targets if i<=n)
    for n in range(385,65537):
        assert R(data[n][0]).log()<-ln2*rate(n)*n,n
    last=65536
    for l,r,c in blocks():
        assert last+1==l<=r and R(c)>0
        for n in [l]+[i for i,h in targets if l<i<=r]:
            assert (gamma-ln2*rate(n))*R(n).root(3)**2>R(c),n
        last=r
    assert last==99999999
    def tail(n,h):
        for i,k,c,b,d in scaled():
            k,c,b,d=map(R,(k,c,b,d))
            if n<i:continue
            assert c>0 and b>d>=0
            if (k-R(h))*n*ln2>c*R(n).root(3)+b+d*(R(n)/i).log():
                return True
        return False
    assert tail(10**8,targets[-1][1])
    for n,h in targets:
        print("PASS",h,"from",n)
    for t in (".60439",".604395",".604399",".6044",".6044005"):
        l,r=10**8,10**12
        assert tail(r,t)
        while l<r:
            m=(l+r)//2
            if tail(m,t):r=m
            else:l=m+1
        print("PASS",t,"from",l,"via scaled profiles alone")


def test_interface():
    cases={10**8,4*10**9,5*10**9,2*10**12,10**15,10**16,2*10**16,10**18,10**40}
    cases.update(k*10**8 for k,g in CONTOUR)
    cases.update(n for n,*_ in scaled())
    cases.update(l for l,r,c in blocks())
    cases=cases.union({k-1 for k in cases})
    for n in sorted(cases):
        s,path=density(n)
        assert (HERE/path.split()[0]).is_file()
        if n>65536:
            with ctx.workprec(240+n.bit_length()):
                m,e=s.split('e')
                y=R(m).log()+int(e)*R(10).log()
                assert y<0 and any(x<y and key==path for x,key in analytic(n)),n
    for n,h in [(10**15,".60440288"),(10**16,".604402884"),(10**18,".604402888")]:
        s,path=density(n)
        m,e=s.split('e')
        assert R(m).log()+int(e)*R(10).log()<-ln2*R(h)*n
        print("PASS",h,"from",n,"using",path)
    print("PASS",len(cases),"dimension lookups")


if __name__=="__main__":
    thresholds()
    test_interface()
