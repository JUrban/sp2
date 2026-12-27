// Floating-point separation of ten tests with short objects in all three cosets.
#include <cmath>
#include <algorithm>
namespace {
struct fit {
 int k,p,d,nz;
 double beta, gam;
 const double *G,*Z;
 double L(int c) const{return c==2?beta:1.;}
 static int col(int i,int j){return j*(j+1)/2+i;}
 double angle(int i,int j,double r,double s,double w,bool taper) const {
    double R[24],S[24];
    auto pol=[&](double x,double *V){
        double t=2*x-1;
        V[0]=1;V[1]=t;
        for(int i=2;i<k;++i)V[i]=2*t*V[i-1]-V[i-2];
    };
    pol(r-L(i),R);pol(s-L(j),S);
    double h=sqrt(r*s),t=w/(2*h);
    double prev=0.,cur=1.,v=0.;
    const double *q=G+col(i,j)*(2*p+1)*k*k;
    for(int u=0;u<=2*p;++u){
       if(i||u%2==0){
          double z0=0.;
          for(int l=0;l<k;l++){
              double h0=0.;
              for(int m=0;m<k;m++)h0+=*q++*S[m];
              z0+=R[l]*h0;
          }
          v+=z0*cur*((u%2)?h:1.);
       }
       double y=((2*u+14)*t*cur-u*prev)/(u+14);
       prev=cur;cur=y;
    }
    if(taper)v*=(1+L(i)-r)*(1+L(j)-s);
    return v;
 }
 double radial(int i,double s) const {
    if(i>=nz)return 0.;
    double y=s*16.;
    const double *z=Z+i*(d+1);
    double prev=0.,cur=1.,v=0.;
    for(int j=0;j<=d;++j){
       v+=z[j]*cur;
       double q=((2*j+8-y)*cur-j*prev)/(j+8);
       prev=cur;cur=q;
    }
    return v*exp(-s*8.)*(i?65535.:131070.);
 }
 double calc(int c,double x,double y,double z) const {
    if(c<4){
        int i=c==3?1:c,j=c==3?2:0;
        double r=x+L(i),s=y+L(i),a=z+L(j);
        int q=std::min(i,j),m=std::max(i,j);
        auto term=[&](double u,double v){
            return angle(q,m,j>i?u:a,j>i?a:u,u+a-v,true)+radial(i+j,2*(u+a)-v);
        };
        return angle(i,i,r,s,(c==3?-1:1)*(r+s-a),true)+radial(c==3?0:2*i,2*(r+s)-a)+term(r,s)+term(s,r);
    }
    int I[]={0,0,1,0,1,2};
    int J[]={0,1,1,2,2,2};
    int i=I[c-4],j=J[c-4];
    double r=x+L(i),s=y+L(j);
    double lo=i==0?0.:(c==6?1+beta:(c==8?gam:0.))-r-s;
    double hi=r+s-(c==7?1+beta:2.);
    return angle(i,j,r,s,lo+(hi-lo)*z,false);
 }
};
}
extern "C" void scan(int k,int p,int d,int nz,double beta,double gam,const double* G,const double* Z,int i,int m,const double *xs,double *out) {
    fit f{k,p,d,nz,beta,gam,G,Z};
    for(int j=0;j<m;j++,xs+=3)out[j]=f.calc(i,xs[0],xs[1],xs[2]);
}
