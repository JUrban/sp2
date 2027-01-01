import reverse
from math import sqrt,isqrt
from energy import energy
def capacity(D):
    b=1+isqrt(255//D)
    if D in (4,16,64):return 25.6
    if D==8:b=8
    elif D==12:b=6
    elif D==17:b=5
    elif D in range(29,41):b=4
    elif D in range(65,88):b=3
    return min(1,2/b)*256/sqrt(D)
old=reverse.bound
reverse.bound=lambda*x:min([old(*x),energy(*x)],key=lambda p:p[0])
new=open("reverse.py").read().split("def table",1)[1].split('if __name__',1)[0].replace('u=min(256/sqrt(D),A)','u=min(capacity(D),A)').replace('B=bound','B=reverse.bound').replace('ct(D),bound','ct(D),reverse.bound')
from reverse import charge
exec("def table"+new)
if __name__=="__main__":
 for l in (3,3.2,3.4,3.5,3.6,3.8,4,5,6,7,9,12):
    X=table(loss=l,cut=14)
    print(l,*[round(X[i][0],2) for i in [1,4,9,16,25,36,64]],round(31.96-l,2),X[1][2])
