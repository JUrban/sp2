"""Exact and interval replay of a 16D common-neighbor certificate.

No floating-point search dependencies. Invoke from the unpacked repository.
"""
import json
import sys
import argparse
from hashlib import sha256
from pathlib import Path
from math import factorial
from tempfile import TemporaryDirectory
from flint import fmpq as Q, fmpq_poly,arb, arb_poly, ctx
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'sprint/a19/bv3'))
sys.path.insert(0,str(ROOT/'sprint/a28/bv3'))
from certificate import dyad, number, positive, gegen, polynomial, approx
from triangle import corrected_sign
from packing import laguerre, ray

def source():
    data=(HERE.parent/'d16/refined.json').read_bytes()
    assert sha256(data).hexdigest()=='4f8efbc0f4b378ba9cdb018403556270762b5ff281de4862d2ee2cf323aa90ed'
    return json.loads(data)

def size(L,h,projected=False):
    """Bound a 1-separated set in a 16-ball of squared radius H."""
    H=(2+h)/2-L/4
    n=16
    if projected:
        H/=1-h*h/L
        n=15
    if H<Q(1,4): return 1
    assert H<1
    t=1-1/(2*H)
    bounds=[]
    if t<0: bounds.append(1-1/t)
    if t<Q(1,n): bounds.append(2*(1-t)/(Q(1,n)-t))
    if 0<t<Q(1,4):
        b=1/(n*t)
        b0=(2*b-t)/n-t*b*b
        assert b0>0 and b*b-2*b*t+Q(3,n+2)>0 and 2*b-t>0
        bounds.append((1+b)**2*(1-t)/b0)
    return int(min(bounds).floor())

def harmonics(a):
    return sum(c*g/g(1) for c,g in zip(a,gegen(16,len(a))[1:],strict=True))

def cap_data(cap,k,shift,scale,a):
    assert cap['dim']==16 and 0<=shift<=1 and scale>0 and min(a)>=0
    assert type(k) is int and k>0
    c=dyad(float.fromhex(cap['s0_hex']))
    T=1/(2*(1-c))
    assert 1<T<2
    p0,n0,f=polynomial(cap,True,shift)
    orig=list(map(number,cap['a']))
    trace=n0-1-sum(orig)
    G0=trace-number(cap['b']['b00'])
    assert G0>=0
    p=1+scale*(p0-1-harmonics(orig))+harmonics(a)
    A=1+sum(a)+shift*(2-shift)*G0*scale
    N=1+sum(a)+trace*scale
    assert 0<A<=N
    return p,f*scale,c,T,N,A

def vector_data(row,cap,scale,a,p,f,c,T,N,A):
    if 'vector' not in row:
        return p,f,c,T,N,A,Q(0)
    # Represent b by a coordinate vector for the scaled Gram form.
    # The self column is Y(1), so b.Y(x) is a polynomial on the sphere.
    v=list(map(Q,row['vector']))
    y=gegen(16,cap['d_bv'])
    assert len(v)==len(y)
    coeff=[scale*sum(number(g)*s for g,s in zip(r,v,strict=True))
            for r in cap['G'][0]['entries']]
    q=sum(x*t for x,t in zip(y,coeff,strict=True))
    B=sum(x*t for x,t in zip(v,coeff,strict=True))
    assert B>=0
    f=scale*polynomial(cap,True,Q(0))[2]+2*q
    A=1+sum(a)+2*q(1)-B
    assert 0<A<=N
    return p,f,c,T,N,A,B

def cap_signs(p,f,c,T,k,h,xs,fees):
    count=positive(f,Q(-1),c)
    half=Q(1,2)
    theta=(1-(1+h)**(-k))/2
    count+=positive(-p,Q(-1),1-xs[-1]/2)
    count+=positive(-p,1-xs[0]/2,half)
    count+=positive(theta*f-p,1-xs[-1]/2,1-xs[0]/2)
    for j,b in enumerate(fees):
        try:
            count+=positive(b-p,1-xs[j+1]/2,1-xs[j]/2)
        except AssertionError as issue:
            raise AssertionError(('pair',j,approx(xs[j]),approx(b))) from issue
    return count,corrected_sign(p,f,k,T)

def interval(P,s,a,b,charges):
    """Prove P(sv) < exp(sv/2) sum c v^(-k), a <= v <= b.
    Convexity gives a lower tangent for positive terms and upper
    secant for the magnitudes of the negative terms.
    """
    assert 1<=a<b and all(k>=0 for _,k in charges)
    stack=[(a,b,0)]
    count=0
    while stack:
        l,u,it=stack.pop()
        m,r=(l+u)/2,(u-l)/2
        B,C=arb(0),arb(0)
        for coeff,k in charges:
            if coeff>0:
                v=arb(coeff)*arb(m)**(-k)*arb(s*m/2).exp()
                B+=v
                C+=v*r*(s/2-k/m)
            elif coeff<0:
                L,U=[arb(coeff)*arb(y)**(-k)*arb(s*y/2).exp() for y in (l,u)]
                B+=(L+U)/2
                C+=(U-L)/2
        G=P(arb_poly([arb(s*m),arb(s*r)]))-arb_poly([B,C])
        if -G[0]>sum(abs(j) for j in G.coeffs()[1:]):
            count+=1
        else:
            assert it<80,('radial',approx(l),approx(u),G[0])
            stack.extend([(l,m,it+1),(m,u,it+1)])
    return count

def endpoint(s,z,cost):
    num=sum(z)+cost
    den=sum(v*(-1)**i for i,v in enumerate(z))
    assert num>0 and den>0
    return (s/8)**8*num/(factorial(8)*den)

def check_kernel(w,exe):
    from certificate import triple_input
    import subprocess
    assert w['dim']==16
    path=Path(exe).with_suffix('.json')
    path.write_text(triple_input(w))
    result=subprocess.run([exe,'--cert',path],text=True,capture_output=True)
    s=result.stdout
    assert (result.returncode==0 and 'C11_INDEPENDENT_CHECK PASS' in s
            and ' dim=16 ' in s and 'exact_rational_ldlt_pd=PASS' in s
            and '3d_domain_T_le_0=PASS' in s),s+result.stderr
    print(s.splitlines()[1],s.splitlines()[2],sep='\n',flush=True)

def combined(h,items):
    from math import comb
    total=sum(v for _,v,_ in items)
    assert total>0
    m=min(k for k,_,_ in items)
    n=max(k for k,_,_ in items)-m
    t=1/(1+h)
    def coeff(i,j):
        return sum(comb(j,r)*comb(n-j,i-r)*t**(j-r)
                    for r in range(min(i,j)+1))/Q(comb(n,i))
    return [sum(a/total*coeff(i,k-m)*p for k,a,p in items) for i in range(n+1)]

def reach(R,h):
    return R+h*max(Q(1),R/2)

def check(w):
    shared=w.get('projected',False)
    assert type(shared) is bool
    aggregate=[]
    base=source() if any('cap' not in r for r in w['caps']) else None
    h=Q(w['h'])
    xs=list(map(Q,w['edges']))
    guard=Q(w.get("guard",w["h"]))
    levels=list(map(Q,w.get("parts",[])))
    if levels:
        assert shared
        import bands
        tables=[list(map(Q,v)) for v in w["fees"]]
        fees=tables[0]
    else:
        assert h==guard
        fees=list(map(Q,w['fees']))
    assert 0<h<1 and 1<xs[0]<xs[-1]<4
    assert all(x<y for x,y in zip(xs,xs[1:]))
    assert len(fees)==len(xs)-1 and min(fees)>=0
    layers=[]
    seen=set()
    paid=[]
    cost=weight=Q(0)
    from strong_verifier import cap as check_source, compile_checker
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        compile_checker(exe)
        for row in w['caps']:
            ref=row if 'cap' in row else base['weighted'][row['source']]
            cap,k,shift=ref['cap'],ref['power'],Q(ref['self_shift'])
            scale=Q(row['scale'])
            a=list(map(Q,row['a']))
            alpha,M=Q(row['alpha']),Q(row['M'])
            assert alpha>=0 and M>0
            p,f,c,T,N,A=cap_data(cap,k,shift,scale,a)
            p,f,c,T,N,A,J=vector_data(row,cap,scale,a,p,f,c,T,N,A)
            key=json.dumps([cap,k,str(shift),str(scale),row['a'],row.get('vector')],sort_keys=True)
            if key not in seen:
                if 'cap' in row:check_kernel(cap,exe)
                else:check_source(cap,16,exe,k,True,shift)
                parts=cap_signs(p,f,c,T,k,guard,xs,[] if shared else fees)
                print('Modified cap PASS',approx(c),'N',approx(N),'A',approx(A),'signs',parts,flush=True)
                seen.add(key)
            if shared:
                assert 1+guard<T
                aggregate.append((k,alpha,p,f) if levels else (k,alpha,p))
            if 'layer' in row:
                from layer_sign import signs
                B,eta,norm=signs(row['layer'],a,p,f,k,T)
                layers.append((T,B,alpha*(2*M*eta-norm)))
            paid.append((T,k,alpha*(2*M-N+A),alpha*(J-A),-alpha*J))
            weight+=alpha
            cost+=alpha*M*M
    if levels:
        bands.verify(aggregate,h,guard,xs,levels,tables)
    elif shared:
        polys=combined(h,aggregate)
        pieces=0
        for g in polys:
            for j,b in enumerate(fees):
                lo,hi=1-xs[j+1]/2,1-xs[j]/2
                t=g(fmpq_poly([(lo+hi)/2,(hi-lo)/2]))
                if t[0]+sum(map(abs,t.coeffs()[1:]))<b:pieces+=1
                else:pieces+=positive(b-g,lo,hi)
        print('Combined polynomials PASS',len(polys),pieces,flush=True)
    s=Q(w['s0'])
    z=list(map(Q,w['laguerre']))
    assert s>0 and len(z)>1
    cuts=sorted(set([Q(1)]+[row[0] for row in paid]+[b for _,b,_ in layers]))
    assert cuts[-1]<xs[0]
    P,H=laguerre(16,z)
    rays=ray(H,Q(0)),ray(-P,s*cuts[-1])
    print("Rays PASS",rays,flush=True)
    ctx.prec=640
    P=arb_poly(P)
    pieces=0
    for l,u in zip(cuts,cuts[1:]):
        costs=[entry for T,k,b,d,e in paid if u<=T for entry in [(b,k),(d,2*k),(e,3*k)]]
        costs.extend((v,0) for a,b,v in layers if a<=l and u<=b)
        pieces+=interval(P,s,l,u,costs)
    print("Short edges PASS",pieces,flush=True)
    pieces=0
    if levels:
        for x,y,fee in bands.windows(h,xs,levels,tables):
            pieces+=interval(P,s,x,y,[(-fee*weight,0)])
    for j,b in enumerate([] if levels else fees):
        if b:
            K=size(xs[j],h,shared)
            right=reach(xs[j+1],h) if shared else xs[j+1]+2*h
            pieces+=interval(P,s,xs[j],right,[(-b*weight*K,0)])
    print("Long edges PASS",pieces,flush=True)
    density=endpoint(s,z,cost)
    upper=Q(w['upper'])
    assert upper-Q(1,10**15)<=density<upper
    print("16D PASS <",upper,'=',format(approx(upper),'.15f'),flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('witness',type=Path,nargs='?',default=HERE/'mid.json')
    args=parser.parse_args()
    check(json.loads(args.witness.read_text()))
