"""Combine complete radial and angular witnesses on all count cases."""
from graph import base
import radial as tangents
from radial import pm
from itertools import combinations_with_replacement
from core import Q

def combine(radial,pair,coeff,usual,only,wide,both):
    def gain(n,k=0):
        if n<43:return Q(0)
        if k==1:return base(n)+only[n]
        if k==2:return base(n)+both
        return base(n)+usual[n]
    # Unmarked stars
    values=[(6400,'no marks n<=43'),(radial[44]+gain(44,1),'no marks n=44'),
            (radial[45]+gain(45,2),'no marks n=45'),(radial[46]+gain(46),'no marks n>=46')]
    def marked(I,n):
        p=len(I)
        # p marks, counted from the viewpoint of a single one.
        row=0 if p==4 or p==3 and n>=44 else 43 if n<=43 else min(n,46-p)
        assert row in (0,43,44,45)
        def tangent(i):
            v,r,t=coeff[i,row,p]
            return v+r*(n-row)
        g=sum(map(tangent,I))/p-pm*p*(p-1)//2
        if n==43 and I==(0,0):
            return pair[0]-pm+base(43)+wide-110
        if n==44 and p==1 and I[0]<2:
            return g+base(44)+wide
        return g+gain(n,int(n in (44,45) and min(I)>=4 and p<4))
    for p in (1,2,3,4):
        for n in ((0,) if p==4 else range(42,47)):
            val,I=min((marked(I,n),I) for I in combinations_with_replacement(range(len(tangents.marks)),p))
            values.append((val,f'{p} marks n={n} rows {I}'))
    for v,l in values:print(l,float(v),flush=True)
    return min(v for v,l in values)

