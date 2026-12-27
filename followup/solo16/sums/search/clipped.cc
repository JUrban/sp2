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
 const double *co;
 double inv(double x) const {
    // Partial reciprocal 1+x+...+x^h.
    double s=1.;
    for(int j=0;j<int(co[3]);j++)s=1.+x*s;
    return s;
 }
 double ell(double r) const {
    if(r>=co[0])return 0.;
    double s=1.,x=(co[0]-r)/(co[0]-1.);
    for(int j=0;j<int(co[1]);j++)s*=x;
    return s;
 }
 double weighted(double r) const {return ell(r)*(T-r)/(T-1.);}
 double other(double r,int k) const {
    int D=int(co[6*k-2]);
    double t=co[6*k-1],s=co[6*k];
    const double *q=co+14+(k==1?0:int(co[4])+1);
    double y=r*t,v=0.,prev=0.,cur=1.;
    for(int j=0;j<=D;j++){
       v+=q[j]*cur;
       double a=((2*j+8-y)*cur-j*prev)/(j+8);
       prev=cur;cur=a;
    }
    return s*v*exp(-y*.5);
 }
 double ce(double r,double s,double a)const{
    return a>=co[0]?0.:2*weighted(a)*other(2*(r+s)-a,1);
 }
 double extra(double x,double y,double r,double s,double a,bool tri) const {
    double l=ell(r)*ell(s);
    double e=l>0?2*l*other(a,2):0.;
    return e+(1./std::max((1.-x)*(1.-y),co[2]))*(tri?ce(r,s,a):ce(r,a,s)+ce(s,a,r));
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
    if(!c)return angle(x,y,r+s-a,false)+extra(x,y,r,s,a,true)+m1*(angle(x,z,r+a-s,false)+extra(x,z,r,a,s,true))+m2*(angle(y,z,s+a-r,false)+extra(y,z,s,a,r,true));
    double lo=-2*sqrt(r*s),hi=r+s-T;
    double v=lo+(hi-lo)*z,op=r+s-v;
    double l=price(op,r+s-2);
    return angle(x,y,v,false)+extra(x,y,r,s,op,false)+(l>0?l*radial(op):0.);
 }
};
}
extern "C" void scan(int k,int p,int h,double T,const double* G,int nc,const double* arr,int deg,double sigma,double eps,const double* Z,const double* co,int i,int m,const double *xs,double *out) {
    fit f{k,p,h,T,G,nc,arr,deg,sigma,eps,Z,co};
    for(int j=0;j<m;j++,xs+=3)out[j]=f.calc(i,xs[0],xs[1],xs[2]);
}
