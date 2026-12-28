// Fixed-point extension for the four-point inequality.  Each table
// enclosure includes gamma. Use units of 2^-48 for input and output.
#include <diamond_knots.h>
static_assert(0 < DIAMOND && DIAMOND <= 1000000000);
I rational_fixed(W a,W b) {
    check(b>0);
    W q=a*U/b;
    W r=a*U-q*b;
    return {valid(q-(r<0)), valid(q+(r>0))};
}
J diamond_window(const J &r){
    J u=-larger(-1,-larger(0,(r-1)*J(rational_fixed(2000,9))));
    J w=sq(u);
    return 1-sq(w)*w;
}
I endpoint(Z a){
    W j=(W(a)-U)*1000;
    if(j<=0||j>=1510*U)return 0;
    int k=int(j>>B);
    W h=j-W(k)*U;
    W c=(U-h)*knots[k]+h*knots[k+1];
    // c is in units of U. Cancel U in the rational scaling.
    W b=W(1000000000000000LL)*100000;
    return I::floor_value(valid((c*DIAMOND)/b));
}
I four_range(I v,I &slope){
    I a=hull(endpoint(v.a),endpoint(v.b));
    W x=(W(v.a)-U)*1000,y=(W(v.b)-U)*1000;
    if(y<0||x>1510*U){slope=I(0);return I(0);}
    // Include slopes on both sides of any knot in [x,y].
    bool have=(x<=0||y>=1510*U);
    slope=I(0);
    for(int k=int(max(W(0),(x-1)>>B));k<=int(min(W(1509),y>>B));k++){
        W u=knots[k],w=knots[k+1];
        if(W(k)*U>=x){
            a=hull(a,rational_fixed(u*DIAMOND,W(1000000000000000LL)*100000));
        }
        I diff=rational_fixed((w-u)*DIAMOND,W(1000000000000000LL)*100);
        slope=have?hull(slope,diff):diff;
        have=true;
    }
    check(have);
    return a;
}
J four_point(J r,J s,J d,I T,const Box &rad){
    if(max(r.v.a,s.v.a)*W(2000)>2009*U)return 0;
    d.tighten(rad);
    if(W(1000)*d.v.a>2510*U)return 0;
    J f;
    I slope,temp;
    f.v=four_range(d.v,slope);
    f.p=four_range(d.p,temp);
    for(int j=0;j<3;j++)f.grad[j]=slope*d.grad[j];
    if(W(2000)*d.v.a<=2009*U){
        J a(rational_fixed(W(83695)*DIAMOND,W(1000000000000000LL)*100));
        f=f-a*diamond_window(d)*(1-(d-1)*J(inverse(T-1)));
    }
    return 2*f*diamond_window(r)*diamond_window(s);
}
