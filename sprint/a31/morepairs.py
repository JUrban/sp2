from pairs import *
def payments():
    from graph import ys
    n=(Q(2),A)
    cuts=[220,222,224,227,233,240,245,247,250,260,280,300,330,350,380,460]
    for x,y in zip(cuts,cuts[1:]):
        residual=0 if x<245 else 5 if x<280 else 35 if x<350 else 110
        h=sum(max(Q(0),f(Q(y,1000)))*c for f,c in zip(ys,[208,126,144]))*Q(2344,24000)
        extra=Q((100*h).ceil(),100)
        t=residual+extra
        interval=(Q(x,1000),Q(y,1000))
        check((n,n,interval),0,None,None,t)
        if x>=350:check((n,n,interval),0,A,B,t+140)
        if x>=350:check((n,n,interval),0,Q(222,100),B,t+154)
        if x>=380:check((n,n,interval),0,Q(206,100),Q(222,100),t+240)
    for x,y,p in [(460,490,110),(490,497,25),(497,500,0)]:
        box=n,n,(Q(x,1000),Q(y,1000))
        check(box,0,None,None,p,rate=Q(3,1000),slope=True)
        check(box,0,A,B,p+140,rate=Q(3,1000),slope=True)
    mid=[(A,Q(206,100),0,70),(Q(206,100),breaks[1],0,120),
         (breaks[1],Q(222,100),1,120),(Q(222,100),breaks[2],1,77),(breaks[2],B,2,77)]
    for lo,hi,j,p in mid:
        d=lo,hi
        if p==70:continue
        check((d,n,(Q(3,10),Q(58,100))),j,A,None,p)
        check((d,n,(Q(34,100),Q(58,100))),j,A,B,p+35)

        if p==120:
            check((n,n,(Q(46,100),Q(49,100))),0,lo,hi,110+2*p,slope=True,rate=Q(3,1000))
if __name__=='__main__':payments()
