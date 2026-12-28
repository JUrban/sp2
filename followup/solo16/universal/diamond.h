// Floating-interval extension for the four-point correction.
// Include in the same namespace as I,J.  DIAMOND gives 10^15 times gamma.
#include <diamond_knots.h>
static_assert(0 < DIAMOND && DIAMOND <= 1000000000);
I diamond_gamma(){ return I(DIAMOND)/I(1.e15); }
J six_taper(const J &x){
    J t=clamp1(vmax(0.,(x-1.)*J(I(2000)/I(9))));
    return 1.-power(t,6);
}
// Enclose the continuous polygonal function and all of its slopes.
// Outside the knot range extend by zero on both sides.
pair<I,I> knot_range(I d){
    I t=(d-I(1))*I(1000);
    need(t.ok());
    if(t.h<0||t.l>1510)return {I(0),I(0)};
    int a=int(max(0.,ceil(t.l)-1)),b=int(min(1509.,floor(t.h)));
    bool start=t.l<=0||t.h>=1510;
    I y,g;
    for(int j=a;j<=b;j++){
        I u=cap(t-I(j),I(0,1));
        I v=I(knots[j+1]-knots[j]);
        I w=I(knots[j])+u*v;
        y=start?hull(y,w):w;
        g=start?hull(g,v):v;
        start=true;
    }
    need(start);
    return {y/I(100000),g/I(100)};
}
J diamond(const J &r,const J &s,const J &d,I T){
    if(max(r.b.l,s.b.l)>(I(2009)/I(2000)).h||d.b.l>2.511)return 0.;
    auto [y,g]=knot_range(d.b);
    J out=unary(d,y,knot_range(d.c).first,g);
    if(d.b.l<=1.005){
        out=out-J(I(83695)/I(100))*six_taper(d)*(1.-(d-1.)*J(inv(T-1)));
    }
    return J(2.*diamond_gamma())*six_taper(r)*six_taper(s)*out;
}
