"""Gram kernel using many stabilizer types. Directed checks for the entire tail."""
from check import *
def verify(n,p,rate,L,widths,radii,halfwidths,verbose=False):
    """Check all dimensions at least n via a fixed box and averaged ambient profile."""
    assert type(n)==int and n>=10000 and 3<=p<=n//2-2
    a,b,u,F,Z,U=data([R(y) for y in read_rows()[p]])
    assert 0<Z<1 and all(f>0 for f in F)
    assert len(b)==len(widths)==len(radii)==len(halfwidths)+1==p-1
    d=[p-i-HALF for i in range(p)]
    f=[p-i-1 for i in range(p-1)]
    L=R(str(L))
    w=[None]+[R(str(y)) for y in widths]
    assert L>0 and all(y>1 for y in w[1:])
    tau=L*T0
    B=(L-tau).max(tau)
    B1=(B+sum(j*k for j,k in zip(u[1:],w[1:])))/u[0]
    bounds=[B1]+w[1:]
    var=[(ONE/3-2/R.pi()**2)*r**2 for r in w[1:]]
    var=[(L**2*V0+sum(j*j*k for j,k in zip(u[1:],var)))/u[0]**2]+var
    m=R(n-2*p-1)
    assert m>0
    T=(1+BOX)/(2*m)

    # Joint stabilizer types with a tilted first row.
    P=[[(-1/(x-y)+1/(1+x+y))/2 for y in b] for x in a]
    grad=[2*sum(P[i][j]*F[i] for i in range(p)) for j in range(p-1)]
    assert grad[0]<0
    co=[z/grad[0] for z in grad]
    assert all(t>0 for t in co)
    rad=[R(str(y)) for y in radii]
    assert rad[0]>HALF
    assert all(type(z)==int and 0<=z<r for z,r in zip(halfwidths,rad[1:]))
    D=[r+HALF for r in rad]
    N=[HALF]+[q+HALF for q in halfwidths]
    D[0]=rad[0]+sum(c*y for c,y in zip(co[1:],D[1:]))
    N[0]=HALF+sum(c*y for c,y in zip(co[1:],N[1:]))
    gain=2*(1-(HALF/rad[0])**2).log()
    for z,r in zip(halfwidths,rad[1:]):
        gain+=R(2*z+1).log()+2*(1-z*(z+1)/(3*r**2)).log()

    X=[x+((r+1)*BOX-y)*T for x,y,r in zip(a,d,bounds)]
    Y=[x+(r*BOX-y)*T for x,y,r in zip(b,f,N)]
    assert X[0]+(p-1)*T<1 and X[-1]>0
    assert all(X[i]>y>X[i+1] for i,y in enumerate(Y))

    # Dimension estimate.
    D0=-sum(j*k for j,k in zip(u,d))+sum(h(j)*k for j,k in zip(b,f))
    W=dim_prefactor(X,T,p,True)/dim_prefactor(Y,T,p,False)
    W/= (2*R.pi()).sqrt()
    D1=sum(((1+1/y)/12+(q+r)**2/(2*A(y))).upper() for y,q,r in zip(Y,f,N))/m
    D2=h(b[0])/2+sum(abs(h(x)-h(b[0])*c)*r for c,x,r in zip(co[1:],b[1:],N[1:]))
    step=u[0]
    S=2/(1-(-step/2).exp())*(-1+step/(2*(step/2).expm1())).exp()/(I0*L**3).sqrt()
    S*=prod(1/(x.sqrt()*(R.pi()/(4*x)).sin()) for x in w[1:])
    logcost=-(2*p+1)*U+tau+D0+D1+D2+(step*S*S*W).log()-m.log()/2-gain

    # Angular estimates aggregated at fixed m_0.
    kinetic=linear=quadratic=laplace=opquad=R(0)
    tilt=abs(grad[0])*rad[0]/Z
    for i,x in enumerate(a):
        e=u[i]**2*K0/(2*L**2)
        theta=R.pi()/(2*w[i]) if i else R(0)
        kinetic+=(e+theta**2/2)*F[i]/Z
        if i==0:
            g=HALF/x+HALF/(1+x)-2/(1+2*x)
            g+=sum(1/(x-y)+1/(1+x+y) for y in b)
            g-=sum(1/(x-y)+1/(1+x+y) for y in a[1:])
        else:
            g=-1/(a[0]-x)-1/(1+a[0]+x)
        linear+=abs(g)*(B+u[i]/2)*e/u[0]*F[i]/Z
        r=bounds[i]+1
        def penalty(q):
            assert q>r/m
            return 1/(2*q*(q-r/m))
        z=(penalty(x)+penalty(1+x))/2
        opnorm=operror=R(0)
        for j,y in enumerate(b):
            for q in [abs(x-y),1+x+y]:
                z+=penalty(q)
                lo=q-r/m
                ll=lo-D[j]/m
                assert ll>0
                opnorm+=D[j]/(2*ll)
                operror+=(var[i]+HALF).sqrt()*D[j]/(q*lo)+D[j]**2/(2*lo*ll)
        quadratic+=z*(var[i]+HALF)*F[i]/Z
        opquad+=(operror+opnorm**2/4)*F[i]/Z
        Hess=u[i]**2*K2.sqrt()/L**2+2*u[i]*theta*K0.sqrt()/L+theta**2
        pmax=sum(abs(t)*y for t,y in zip(P[i],D))
        laplace+=2*Hess*pmax*F[i]/Z
    E=U+R(str(rate))*R(2).log()+(Z/2).log()/2+kinetic
    logradial=1+(R(n+2)/2).log()-(1-(R(9)/10)**n).log()
    score=n*E+logcost+n/m*(linear+tilt+laplace+(quadratic+opquad)/m)+logradial
    slope=E+1/R(n+2)
    if verbose:
        print(n,p,rate,"score",score,"slope",slope)
        print("gain, angle, laplace, tilt, D1, D2",[float(t) for t in
              [gain,opquad*n/m**2,laplace*n/m,tilt*n/m,D1,D2]])
    return score,slope

cases_mix=[
    (239000000,6,'.60439',5144,[3547,1326,425,102,13],[1,380,144,44,9],[293,111,34,7]),
    (20000000000,9,'.6044',22470,[37788,17229,7837,3211,1148,349,82,10],
     [1,4334,2124,981,402,140,39,7],[3337,1635,755,309,108,30,5]),
    (866000000000,9,'.6044005',78806,[248210,113168,51500,21097,7545,2293,543,76],
     [1,28930,14201,6555,2680,938,266,53],[22276,10934,5047,2064,722,205,41]),
    (32340000000000,9,'.60440054',263338,[1515747,691469,314627,128845,46098,14014,3324,469],
     [1,178126,87485,40353,16477,5759,1636,332],[137157,67363,31072,12688,4434,1260,256])
]
if __name__=="__main__":
    for case in cases_mix:
        score,slope=verify(*case,verbose=True)
        assert score<R("-.05") and slope<0
