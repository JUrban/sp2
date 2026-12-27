// Floating-point oracle for the unrestricted packing inequality.
#include <cmath>
#include <algorithm>
namespace {
struct fit {
 int k,p,h;
 double T;
 const double *G;
 double angle(double x,double y,double w,bool taper) const {
    double R[24],S[24];
    auto pol=[&](double u,double *V){
        double t=2*u-1;
        V[0]=1;V[1]=t;
        for(int i=2;i<k;++i)V[i]=2*t*V[i-1]-V[i-2];
    };
    pol(x,R);pol(y,S);
    double r=1+(T-1)*x,s=1+(T-1)*y;
    double z=sqrt(r*s),t=w/(2*z);
    double prev=0.,cur=1.,v=0.;
    const double *q=G;
    for(int u=0;u<=2*p;++u){
       double z0=0.;
       for(int l=0;l<k;l++){
          double h0=0.;
          for(int m=0;m<k;m++)h0+=*q++*S[m];
          z0+=R[l]*h0;
       }
       v+=z0*cur*((u%2)?z:1.);
       double a=((2*u+14)*t*cur-u*prev)/(u+14);
       prev=cur;cur=a;
    }
    if(taper)for(int j=0;j<h;++j)v*=(1-x)*(1-y);
    return v;
 }
 double calc(int c,double x,double y,double z) const {
    double m1=1.,m2=1.;
    if(!c){
       for(int l=0;l<h;++l){m1*=z;m2*=y*z;}
       z=1-x*y*z;y=1-x*y;x=1-x;
    }
    double r=1+(T-1)*x,s=1+(T-1)*y,a=1+(T-1)*z;
    if(!c)return angle(x,y,r+s-a,false)+m1*angle(x,z,r+a-s,false)+m2*angle(y,z,s+a-r,false);
    double lo=-r-s,hi=r+s-T;
    return angle(x,y,lo+(hi-lo)*z,false);
 }
};
}
extern "C" void scan(int k,int p,int h,double T,const double* G,int i,int m,const double *xs,double *out) {
    fit f{k,p,h,T,G};
    for(int j=0;j<m;j++,xs+=3)out[j]=f.calc(i,xs[0],xs[1],xs[2]);
}
