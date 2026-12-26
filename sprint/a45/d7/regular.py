from volume import *
from radial import positive
# dim-7 regular majorant, all lengths scaled by 10^6
v=Q(25939219,10**7)
slope=Q(42)
width=Q(5,1000)
def majorant():
    h=width*3*X
    M=ratio-h/2
    q=6+2*h
    L=half+h
    assert width<=Q(1,100)
    num=Poly()
    for k in range(7):
        term=sum(comb(k,j)*mom[j]*q**j*(L-q/3)**(k-j) for j in range(k+1))
        num+=coeffs[k]*M**k*(q*L)**(6-k)*term
    prod=Q(98696045,10**7)*10**6/120*M**5*num
    assert v>slope*3*width
    positive((half-h)*((q*L)**6*(v-slope*h))**2-prod**2)
def compare(t,U,eps):
    from triples import bern_exact
    assert set(t)<={6,7}
    R=U.copy()
    R[0,0,0]+=v+eps
    box=[]
    for j,k in enumerate(t):
        R[0,0,0]-=slope*half*(1 if k==6 else -1)
        R[tuple(int(i==j) for i in range(3))]+=slope*(1 if k==6 else -1)
        box.append((half-width,half) if k==6 else (half,half+width))
    assert max(bern_exact(R,box).ravel())<=0
def inside(box):
    return min(a for a,b in box)>=half-width and max(b for a,b in box)<=half+width
if __name__=='__main__':
    majorant()
    from triples import poly
    for j in range(4):
        t=(6,)*j+(7,)*(3-j)
        compare(t,poly(0,t),Q(1,1000))
