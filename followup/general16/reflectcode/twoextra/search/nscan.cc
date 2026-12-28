// Floating point search only, independent from verification.
#include <cmath>
namespace {
struct fit {
 int k,p,d,e;
 double c,delta;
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
};
}
extern "C" void scan(int k,int p,int d,int e,double scale,double delta,const double *G,const double *Z,const double *coef,const int *rad,int count,int m,const double *x,double *y){
    fit f{k,p,d,e,scale,delta,G,Z};
    for(int i=0;i<m;i++,x+=3){
        if(!count)y[i]=f.angle(x[0],x[1],2+(x[0]+x[1]-2)*x[2],0);
        else {
            double v=0;
            for(int j=0;j<3;j++){
                double r=x[j],s=x[(j+1)%3],a=x[(j+2)%3];
                v+=f.angle(r,s,a,j)*f.taper(r)*f.taper(s)+coef[j]*f.radial(2*(r+s)-a,rad[j]);
            }
            y[i]=v;
        }
    }
}
