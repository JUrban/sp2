// Floating-point oracle for the unrestricted packing inequality.
#include <cmath>
#include <algorithm>
namespace {
struct fit {
 int k,p,h;
 double T;
 const double *G;
 int nc;
 const double *arr;
 int deg;
 double sigma,eps;
 const double *Z;
 const double *E;
 double phi(double r)const{
    if(r>=E[0])return 0.;
    double x=(E[0]-r)/(E[0]-1.);
    double w=x;
    for(int j=1;j<E[1];j++)w*=x;
    return w;
 }
 double ratio(double r)const{
    return r>=E[0]?0.:phi(r)*(T-1)/(T-r);
 }
 double gauss(double u,bool isC)const{
    int k=int(E[isC?7:6]);
    const double* z=E+9+(isC?int(E[6])+1:0);
    double y=E[isC?3:2]*u,prev=0,cur=1,v=0;
    for(int j=0;j<=k;j++){
        v+=z[j]*cur;
        double q=((2*j+8-y)*cur-j*prev)/(j+8.);
        prev=cur;cur=q;
    }
    return v*exp(-y/2.)*131070.*E[isC?5:4];
 }
 double sh(double r,double s,double d,double scale,double price)const{
    double ret=0.;
    if(r<E[0]&&s<E[0])ret=scale*ratio(r)*ratio(s)*gauss(d,true);
    if(d<E[0])ret+=price*phi(d)*gauss(2*(r+s)-d,false);
    return ret;
 }
 double lon(double r,double s,double d)const{
    if(r>=E[0])return 0;
    return ratio(r)*gauss(2*(s+d)-r,false)/std::max(2*E[8],(T-s)/(T-1.));
 }
 double radial(double s) const {
    double y=s*sigma;
    double prev=0.,cur=1.,v=0.;
    for(int j=0;j<=deg;++j){
       v+=Z[j]*cur;
       double q=((2*j+8-y)*cur-j*prev)/(j+8);
       prev=cur;cur=q;
    }
    return v*exp(-y/2.)*131070.;
 }
 double price(double s,double u) const {
    if(u>=eps)return 0.;
    double g=2*(1.+eps*.5-s*.25)/(1.-eps*eps/T);
    double v=std::max(1.-g,.5-7.*g/15.);
    for(double b:{.25,.33,.4,.5,.75,1.,2.,4.}){
        v=std::max(v,((1./15.+b*b)-g*((1-2*b)/15.+b*b))/((1+b)*(1+b)));
    }
    double D=.5*s-1.;
    v=std::max(v,D-6.*eps*eps);
    for(int n=1;n<=9;n++) v=std::max(v,std::min(1./n,32*(D-eps)-31./(n+1)));
    for(double b:{.33,.4,.5,.6,.75,1.,1.25,1.5}){
        double av=((1./15.+b*b)-(1.-D)*((1-2*b)/15.+b*b))/((1+b)*(1+b));
        v=std::max(v,av-(1+(b>=1.))*eps*eps);
    }
    return std::min(1.,std::max(0.,v))*(1.-(u/eps)*(u/eps));
 }
 double corr(double x,double y,double t) const {
    const double *a=arr;
    double res=0.;
    for(int u=0;u<nc;u++){
       int ell=int(*a++),m=int(*a++),b=int(*a++);
       double f=*a++,c=*a++,rho=*a++;
       double l=(2*t+1-c)/(1+c);
       double C[64],X[24],Y[24];
       auto pol=[](double t,double *v,int n){
         v[0]=1;v[1]=t;
         for(int j=2;j<n;j++)v[j]=2*t*v[j-1]-v[j-2];
       };
       pol(2*x-1,X,ell);pol(2*y-1,Y,ell);pol(l,C,m);
       double px=1.,py=1.,tx=1.,ty=1.;
       for(int j=0;j<b;j++){px*=std::max(0.,1-f*x);py*=std::max(0.,1-f*y);}
       for(int j=0;j<h;j++){tx*=1-x;ty*=1-y;}
       double diag=0.;
       for(int j=0;j<m;j++)diag+=C[j]*(*a++);
       double cross=0.;
       for(int j=0;j<ell;j++){
         double h0=0.;
         for(int i=0;i<=(m-1)/2;i++)h0+=C[i]*(*a++);
         cross+=(X[j]+Y[j])*h0;
       }
       res+=px*py*(rho*(px*tx+py*ty)*diag+2*cross);
    }
    return res;
 }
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
    return v+corr(x,y,t);
 }
 double calc(int c,double x,double y,double z) const {
    double m1=1.,m2=1.;
    if(!c){
       for(int l=0;l<h;++l){m1*=z;m2*=y*z;}
       z=1-x*y*z;y=1-x*y;x=1-x;
    }
    double r=1+(T-1)*x,s=1+(T-1)*y,a=1+(T-1)*z;
    if(!c){
        double pr=1./std::max(E[8]*(T-E[0])/(T-1.),(1-x)*(1-y));
        return angle(x,y,r+s-a,false)+m1*angle(x,z,r+a-s,false)+m2*angle(y,z,s+a-r,false)+sh(r,s,a,1.,pr)+sh(r,a,s,m1,pr)+sh(s,a,r,m2,pr);
    }
    double lo=-2*sqrt(r*s),hi=r+s-T;
    double v=lo+(hi-lo)*z,op=r+s-v;
    double l=price(op,r+s-2);
    return angle(x,y,v,false)+(l>0?l*radial(op):0.)+sh(r,s,op,1.,0.)+lon(r,s,op)+lon(s,r,op);
 }
};
}
extern "C" void scan(int k,int p,int h,double T,const double* G,int nc,const double* arr,int deg,double sigma,double eps,const double* Z,const double* E,int i,int m,const double *xs,double *out) {
    fit f{k,p,h,T,G,nc,arr,deg,sigma,eps,Z,E};
    for(int j=0;j<m;j++,xs+=3)out[j]=f.calc(i,xs[0],xs[1],xs[2]);
}
