// Floating evaluation of the nine three-variable tests for adaptive search.
#include <cmath>
namespace {
struct fit {
 int k[2],p,d,ex[2],K;
 double l,h,c,dec[2];
 const double *G,*Z,*C;
 void feats(double x,int t,double *v)const{
   double u=x-(t?1:l);
   double y=2*u/(t?h-1:1-l)-1;
   v[0]=pow(1-dec[t]*u,ex[t]);v[1]=y*v[0];
   for(int j=2;j<k[t];j++)v[j]=2*y*v[j-1]-v[j-2];
 }
 double ker(double r,double s,double a,int i,int j)const{
    double R[32],S[32];feats(r,i,R);feats(s,j,S);
    double t=(r+s-a)/(2*sqrt(r*s)),prev=0.,cur=1.,v=0.;
    const double *q=G+i*k[0]*K+j*k[0];
    for(int h0=0;h0<=2*p;h0++){
       if(!(h0%2)){
          double z0=0.;
          for(int u=0;u<k[i];u++){
              double h1=0.;
              for(int w=0;w<k[j];w++)h1+=q[u*K+w]*S[w];
              z0+=R[u]*h1;
          }
          v+=z0*cur;
          q+=K*K;
       }
       double y=((2*h0+14)*t*cur-h0*prev)/(h0+14);
       prev=cur;cur=y;
    }
    return v;
 }
 double radial(double s)const{
    double y=s*c;double prev=0.,cur=1.,v=0.;
    for(int j=0;j<=d;j++){
       v+=Z[j]*cur;
       double q=((2*j+8-y)*cur-j*prev)/(j+8.);
       prev=cur;cur=q;
    }
    return (2*65535)*exp(-y*.5)*v;
 }
 double one(double s,int i)const{
    double R[32];feats(s,i,R);
    double v=radial(s)+.5*ker(s,s,0,i,i);
    for(int j=0;j<k[i];j++)v+=R[j]*C[j+k[0]*i];
    return v;
 }
 double mixed(double r,double s,double a)const{return ker(r,a,s,0,1)+ker(s,a,r,0,1);}
 double test(double r,double s,double a,int t)const{
    if(t==12)return ker(s,a,r,1,1)+ker(r,a,s,0,1);
    if(t==0||t==1)return ker(r,s,a,t,1);
    if(t==2||t==3){
        int i=t-2;
        return ker(r,s,a,i,1)+ker(r,a,s,i,1)+ker(s,a,r,1,1);
    }
    double b=2*(r+s)-a;
    if(t>=4&&t<=8){
        double v=ker(r,s,a,0,0);
        if(t==4||t==5||t==7)v+=mixed(r,s,a);
        if(t==4)v+=mixed(r,s,b);
        if(t==4||t==5)v+=one(a,1);
        if(t==6)v+=radial(a);
        return v+(t==4?one(b,1):radial(b));
    }
    if(t==9)return one(r,1);
    return one(r,0)+(t==10?(ker(r,4*r,r,0,1)+one(4*r,1)):radial(4*r));
 }
};
}
extern "C" void scan(const double *par,const double *G,const double *Z,const double *C,int test,int m,const double *x,double *y){
    fit f{{(int)par[0],(int)par[1]},(int)par[2],(int)par[3],{(int)par[4],(int)par[5]},(int)(par[0]+par[1]),par[6],par[7],par[8],{par[9],par[10]},G,Z,C};
    for(int i=0;i<m;i++,x+=3)y[i]=f.test(x[0],x[1],x[2],test);
}
