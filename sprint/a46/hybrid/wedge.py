"""Exact packing and directed angular comparison for a mandatory extra edge."""
from check import *
def wedge():
    sites['U']=((Q(999,1000),)*2,(h,)*4+(Q(1,20),0,0))
    sites['V']=((h,-Q(1,40)),v)
    sites['T']=((1+h,-Q(1,40)),(h+1,)+(h,)*6)
    selected=set()
    for i,j in combinations(sites,2):
        p,t=sites[i];q,s=sites[j]
        c=planar(p,q);S,D=quantities(t,s)
        assert c+D>=2,(i,j,c,D)
        if c<2 and S<=bound(c):
            selected.add(i+j)
    print('Selected edges',sorted(selected))
    assert selected=={'PE','PN','PW','PS','VT'}
    for z in [(h,h),(Q(499,1000),h),(h,Q(499,1000))]:
        assert planar(z,sites['V'][0])<planar(z,sites['P'][0])
    x,y=diff(sites['U'][0],sites['V'][0])
    c=x*x+y*y
    tangent=(c-x)/(2*y)
    assert 0<tangent<h
    # The bisectors of VU and VT meet at (1/2,tangent) relative to V.
    value=(2*c-(1+c)*x)/(8*y)
    t=Q(1113,1000)
    assert t>2*Q(22,7)*Q(177,1000)
    lower=1-t**2/2+t**4/24-t**6/720
    assert lower>0 and c*lower**2>x**2
    print('Wedge',value,'below 177/1000, angular target larger')
    assert value<Q(177,1000)
if __name__=='__main__':
    assert __debug__
    wedge()
