"""Directed checks for the window argument at squared link cutoff 1.2499."""
from pathlib import Path
assert __debug__
path=Path(__file__).with_name('robust.py')
source=path.read_text()
needle='z=Q(1,10**10)'
assert source.count(needle)==1
scope={'__name__':'window_checks'}
exec(compile(source.replace(needle,'z=Q(1,10**4)'),str(path),'exec'),scope)
A,Q,pi,root,z,phi=[scope[s] for s in ('A','Q','pi','root','z','phi')]
assert z==Q(1,10**4)
for routine in ('angular','corners','blocks'):
    scope[routine]()
# A near-zero weak group has sum of excesses less than .000251.
def num(s):
    # decimals supplied as strings
    n,m=s.split('.')
    return Q(int(n+m),10**len(m))
W=num('1.2499')
minarea=root(1-z)/2
assert Q(1,2)-minarea<num('0.0000251')
assert (Q(1,2)+Q(1,10**9)-minarea)*10<num('0.000251')
assert 2*root(num('0.000126')**2+num('0.000171')**2)<num('0.0005')
# From Y,c >= W, X >= 1 with sum of increments <= .000251.
u=num('0.000126')
yl=W-(1+num('0.000251'))/4-u*u
yh=W+num('0.000251')/2-Q(1,4)
assert (u*u+(root(yl)-1)**2).sqrt()<num('0.0002')
assert (u*u+(root(yh)-1)**2).sqrt()<num('0.0002')
assert minarea>num('0.49997')
assert num('0.0000251')<Q(53,100)*pi*num('0.004')**2
# Checks for the cyclic words and the short paths in a tight star.
angle=A(Q(1,2)).atan()
small=Q(1,10**6)
assert 2*angle-small>Q(9,10)
assert pi/2-angle-small>Q(9,10)
options=[]
for a in range(8):
    for b in range(8):
        for c in range(8):
            if a+b+c>7:continue
            val=a*pi/2+b*(pi/2-angle)+c*2*angle
            if a+b==4 and b==2*c:
                options.append((a,b,c))
            else:
                assert abs(val-2*pi)>10*small
assert options==[(0,4,2),(2,2,1),(4,0,0)]
degree=pi/180
assert (pi/2-angle+small).sin()<num('0.90')
assert (46*degree).cos()>num('0.69')
assert root(2)*(num('0.695'))<1
assert root(W)*num('0.71')>num('0.78')
assert (46*degree-10*small).cos()<num('0.695')
assert (46*degree-10*small).sin()>num('0.71')
assert 2+(1+small)**2-2*root(2)*num('0.69')<num('1.05')
assert num('0.501')**2+num('0.416')**2<num('0.45')
print('weak-group and short-path constants passed')
L=10**42
M=10**86
assert 6*(L+81)**2<M
assert A(M)<A(4)**200
assert 2*Q(1,10**32)*30**6/Q(1,10**18)<Q(1,100)
assert Q(L**2,(L-20)**2)*Q(55,100)<Q(60,100)
assert Q(2,5)*Q(1,10**18)*(L-40)**2/81**2>10**16*L
print('window constants passed')
