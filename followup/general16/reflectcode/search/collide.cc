// Floating point search only, independent from verification.
#include <cmath>
namespace {
struct fit {
 int k,p,d,e,mode;
 double c,delta,x0,x1,extra;
 const double *G,*Z;
 double taper(double x) const {
    return (2-x)*(e>=0?pow(1-delta*(x-1),e):exp(-delta*(x-1)));
 }
 double angle(double r,double s,double a,int h) const {
    double R[24],S[24];
    auto pol=[&](double x,double *V){
        double t=2*x-3;
        V[0]=1;V[1]=t;
        for(int i=2;i<k;++i)V[i]=2*t*V[i-1]-V[i-2];
    };
    pol(r,R);pol(s,S);
    double t=(r+s-a)/(2*sqrt(r*s)),prev=0.,cur=1.,v=0.;
    const double *q=G+h*k*k*(p+1);
    for(int j=0;j<=2*p;++j){
       if(j%2==0){
          double z0=0.;
          for(int i=0;i<k;i++){
              double h0=0.;
              for(int l=0;l<k;l++)h0+=*q++*S[l];
              z0+=R[i]*h0;
          }
          v+=z0*cur;
       }
       double y=((2*j+14)*t*cur-j*prev)/(j+14);
       prev=cur;cur=y;
    }
    return v;
 }
 double radial(double s,int h) const {
    double y=s*c;
    double prev=0.,cur=1.,v=0.;
    const double *z=Z+h*(d+1);
    for(int j=0;j<=d;j++){
       v+=z[j]*cur;
       double q=((2*j+8-y)*cur-j*prev)/(j+8.);
       prev=cur;cur=q;
    }
    return (2*65535)*exp(-y*.5)*v;
 }
 double tri(double r,double s,double a,int h) const {
    double b=2*(r+s)-a;
    double f=h==1?.5:h==2?1./3:1.;
    double val=angle(r,s,a,h)*taper(r)*taper(s)+f*radial(b,h>=2);
    if(h==2 && b>=x0 && b<=x1) {
        double y=(b-x0)/(x1-x0);
        if(mode==1) val+=extra*fmin(2.,6.75*y*(1-y)*(1.5*(a+b-4)/(x1-x0)-y));
        else if (b>x0) val+=extra*fmin(1.,fmin(80*(b-x0),80*(x1-b)))*fmin(2.,1.5*(a+b-4)/(b-x0)-1);
    }
    return val;
 }
 double test(double x,double y,double z,int i) const {
    if(i<4) return angle(x,y,2+(x+y-2)*z,i);
    int h=i==4?0:i==5?2:1;
    if(i==6)return tri(x,y,z,1)+tri(z,x,y,3)+tri(z,y,x,3);
    return tri(x,y,z,h)+tri(y,z,x,h)+tri(z,x,y,h);
 }
};
}
extern "C" void scan(int k,int p,int d,int e,int mode,double c,double delta,double x0,double x1,double extra,const double *G,const double *z,int test,int m,const double *xs,double *out) {
    fit f{k,p,d,e,mode,c,delta,x0,x1,extra,G,z};
    for(int i=0;i<m;i++,xs+=3)out[i]=f.test(xs[0],xs[1],xs[2],test);
}
