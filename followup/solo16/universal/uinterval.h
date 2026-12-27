// Outward-rounded interval and first derivative arithmetic.
// Compile in strict IEEE mode.
#include <algorithm>
#include <array>
#include <bit>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <limits>
#include <vector>
#include <utility>
#include <stdexcept>
#ifdef __FAST_MATH__
#error Fast math is incompatible with outward rounding
#endif
namespace {
using namespace std;
void need(bool x,const char *s="invalid data"){if(!x)throw runtime_error(s);}
static_assert(numeric_limits<double>::is_iec559 && sizeof(double)==8);
static_assert(endian::native==endian::little);
static_assert(sizeof(int)==4);
constexpr double inf=numeric_limits<double>::infinity();
double up(double x) {
    if(x==0.)return numeric_limits<double>::denorm_min();
    uint64_t b=bit_cast<uint64_t>(x);
    return bit_cast<double>(x>0 ? b+1 : b-1);
}
double dn(double x){return -up(-x);}
struct I {
    double l,h;
    I():l(0.),h(0.){}
    I(double a):l(a),h(a){}
    I(double a,double b):l(a),h(b){}
    double mid() const {return .5*(l+h);}
    double absmax() const {return max(-l,h);}
    bool ok() const {return isfinite(l)&&isfinite(h)&&l<=h;}
};
I operator-(I a){return {-a.h,-a.l};}
I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a,I b){return {dn(a.l-b.h),up(a.h-b.l)};}
I operator*(I a,I b){
    double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
    return {dn(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s)))};
}
I square(I a){
    double m=a.absmax(),n=max(0.,max(a.l,-a.h));
    return {max(0.,dn(n*n)),up(m*m)};
}
I inv(I a){
    need(a.l>0,"nonpositive denominator");return {dn(1./a.h),up(1./a.l)};
}
I operator/(I a,I b){return a*inv(b);}
I rt(I a){
    need(a.l>0,"nonpositive radicand");return {dn(sqrt(a.l)),up(sqrt(a.h))};
}
I hull(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
I vmax(I a,I b){return {max(a.l,b.l),max(a.h,b.h)};}
I cap(I a,I b){
    I v(max(a.l,b.l),min(a.h,b.h));
    need(v.ok(),"invalid intersection");
    return v;
}
I expneg(I x){
    // Exp(-x) on [0,128]. At x/256 two consecutive partial sums suffice.
    need(x.l>=0.&&x.h<=128.,"exponent out of range");
    x=x*I(1./256.);
    I p=1,v=1;
    for(int k=1;k<=14;k++){
        p=-(p*x)/I(k);
        v=v+p;
    }
    v=hull(v,v-(p*x)/I(15));
    for(int k=0;k<8;k++)v=square(v);
    return v;
}
struct J {
    I b,c,d[3];
    J()=default;
    J(I v):b(v),c(v){}
    J(double v):b(v),c(v){}
    J(I a,I v,int i):b(a),c(v){d[i]=I(1);}
    bool ok()const{return b.ok()&&c.ok()&&d[0].ok()&&d[1].ok()&&d[2].ok();}
};
J operator-(const J &a){
    J r;r.b=-a.b;r.c=-a.c;
    for(int i=0;i<3;i++)r.d[i]=-a.d[i];
    return r;
}
J operator+(const J &a,const J &b){
    J r;r.b=a.b+b.b;r.c=a.c+b.c;
    for(int i=0;i<3;i++)r.d[i]=a.d[i]+b.d[i];
    return r;
}
J operator-(const J &a,const J &b){return a+(-b);}
J operator*(const J &a,const J &b){
    J r;r.b=a.b*b.b;r.c=a.c*b.c;
    for(int i=0;i<3;i++)r.d[i]=a.d[i]*b.b+a.b*b.d[i];
    return r;
}
J unary(const J&a,I value,I center,I grad){
    J r;r.b=value;r.c=center;
    for(int i=0;i<3;i++)r.d[i]=a.d[i]*grad;
    return r;
}
J inv(const J&a){return unary(a,inv(a.b),inv(a.c),-inv(square(a.b)));}
J rt(const J&a){return unary(a,rt(a.b),rt(a.c),I(.5)/rt(a.b));}
J square(const J&a){return unary(a,square(a.b),square(a.c),I(2)*a.b);}
J expneg(const J&a){I w=expneg(a.b);return unary(a,w,expneg(a.c),-w);}
J power(const J&a,int k){
    if(k==0)return 1;
    if(k==1)return a;
    J w=square(power(a,k/2));
    return k%2?w*a:w;
}
J vmax(const J&a,const J&b){
    if(a.b.l>b.b.h)return a;
    if(b.b.l>a.b.h)return b;
    J v;v.b=vmax(a.b,b.b);v.c=vmax(a.c,b.c);
    for(int i=0;i<3;i++)v.d[i]=hull(a.d[i],b.d[i]);
    return v;
}
J clamp1(const J&a){return -vmax(-a,-1.);}
struct Reader{
    FILE *f;
    explicit Reader(const char *s):f(fopen(s,"rb")){need(f!=nullptr);}
    int integer(){int x;need(fread(&x,4,1,f)==1);return x;}
    double real(){double x;need(fread(&x,8,1,f)==1);return x;}
    I range(){double a=real(),b=real();I x(a,b);need(x.ok());return x;}
    void finish(){need(fgetc(f)==EOF&&!ferror(f));fclose(f);}
};
struct Pieces {
    int m,d,lo,hi,r;
    vector<I> a;
    explicit Pieces(Reader &f) {
        m=f.integer();d=f.integer();lo=f.integer();hi=f.integer();r=f.integer();
        need(m>=1&&m<=400&&d>=0&&d<=240&&lo<=hi&&hi-lo<1000&&r>0&&r<=512);
        a.resize((hi-lo+1)*m*(d+1));
        for(auto &x:a)x=f.range();
    }
    int pick(I center) const{return clamp(int(round(center.mid()*r)),lo,hi);}
    const I *coeff(int i,int q)const{return a.data()+((i-lo)*m+q)*(d+1);}
    I base(int i)const{return I(i)/I(r);}
    J eval(const J &x,int q=0)const{
        int i=pick(x.c);
        I z=base(i);
        I b=x.b-z,c=x.c-z;
        const I *h=coeff(i,q);
        I u=h[d],v=u,dp;
        for(int j=d-1;j>=0;j--){
            dp=dp*b+u;
            u=u*b+h[j];v=v*c+h[j];
        }
        return unary(x,u,v,dp);
    }
};

}
