// Floating-point separation only. Each row represents three short lengths,
// or two lengths and a parameter for a non-short output.
#include <algorithm>
#include <cmath>
namespace {
struct fit {
 int k,p,d,n,taper,tail;
 double tau;int ih;
 const double *G,*b,*z;
 double angle(double r,double s,double a,bool reduce,bool odd=false) const {
    const double sq=(r+s-a)*(r+s-a)/(4*r*s);
    double R[24],S[24];
    auto pol=[&](double x,double *V){
        double t=2*x-3;
        V[0]=1;V[1]=t;
        for(int i=2;i<k;++i)V[i]=2*t*V[i-1]-V[i-2];
    };
    pol(r,R);pol(s,S);
    double t=(r+s-a)/(2*sqrt(r*s));
    double prev=0.,cur=1.,v=0.;
    const double *q=G;
    for(int j=0;j<=2*p;++j){
       if(odd||j%2==0){
          double z0=0.;
          for(int i=0;i<k;i++){
              double h=0.;
              for(int l=0;l<k;l++)h+=*q++*S[l];
              z0+=R[i]*h;
          }
          v+=z0*cur;
       }
       double y=((2*j+14)*t*cur-j*prev)/(j+14);
       prev=cur;cur=y;
    }
    if(reduce)for(int j=0;j<taper;j++)v*=(2-r)*(2-s);
    return v;
 }
 double radial(double s) const {
    double y=s*16.;
    double prev=0.,cur=1.,v=0.;
    for(int j=0;j<=d;j++){
       v+=z[j]*cur;
       double q=((2*j+8-y)*cur-j*prev)/(j+8.);
       prev=cur;cur=q;
    }
    return (65535*(2-ih))*exp(-y*.5)*v;
 }
 double rho(double s) const {
    double u=std::max(0.,1.-(s-2.)/tau);
    if(tail==2)return u*u;
    return tail==1?u:pow(u,tail);
 }
 double w(double a) const {
    double q[30],u=1+(a-2.)/tau;
    for(int i=0;i<=n;i++)q[i]=b[3+i];
    for(int i=n;i>=1;i--)for(int j=0;j<i;j++)q[j]+=(q[j+1]-q[j])*u;
    return q[0];
 }
 double tri(double r,double s,double a) const {
    double h=2*(r+s)-a;
    return angle(r,s,a,true)+radial(h)-(h<2+tau?rho(h)*w(a):0.);
 }
 double left(double x,double y,double z) const {
    return tri(x,y,z)+tri(y,z,x)+tri(z,x,y);
 }
 double right(double r,double s,double u) const {
    double a=2.+(r+s-2.)*u,h=2*(r+s)-a;
    double v=b[2]*rho(a)*rho(h);
    for(int j=0;j<taper;j++)v/=std::max(.05,(2-r)*(2-s));
    return angle(r,s,a,false)+v;
 }
};
}
extern "C" void scan(int k,int p,int d,int n,int tail,double tau,double q,const double *G,const double *H,const double *b,const double *a,const double *z,const double *w,int i,int m,const double *xs,double *out) {
    fit f{k,p,d,n,1,tail,tau,0,G,b,z};
    fit g{k,p,d,n,1,tail,tau,0,H,a,w};
    for(int j=0;j<m;j++,xs+=3){
        const auto v=[&](int dim,int color){return 1.+xs[dim]+(color==0?q*(1-xs[dim]):0.);};
        double r=v(0,i==1||i==4),s=v(1,i==1||i==3||i==4);
        if(i==0) out[j]=f.left(r,s,v(2,0));
        if(i==1){
           double t=v(2,0);
           out[j]=f.tri(r,s,t)+g.tri(t,r,s)+g.tri(t,s,r);
        }
        if(i>=2)out[j]=f.right(r,s,xs[2]);
    }
}
