"""Finite six- and seven-dimensional local incidence inequalities."""
from math import comb

for n,B,d,z,k0,r in [(6,36,20,6,7,3),(7,61,32,8,6,2)]:
    for k in range(k0,k0+3):
        cases=[]
        for t in range(k//3+1):
            for p in range((k-3*t)//2+1):
                u=k-3*t-2*p
                S=d*k-6*t-2*p
                E=3*comb(t,2)+2*t*p+2*comb(p,2)+(t+p)*u
                G=(r-1)*u*u//(2*r)
                cost=S+z*k*(k-1)+2*(d//2-1-z)*p+6*(d//2-2-z)*t
                cost+=(d-2*z)*G+(d-2*z-4)*E
                cases.append(S*S-B*cost)
        assert min(cases)>0
        print(n,"chosen",k,"partitions",len(cases),"least contradiction margin",min(cases))
