// Floating search evaluator for the contact orbit problem.
#include<cmath>
#include<algorithm>
using std::abs;
const int J=4,M=16;
struct Fun {
 int r,n,dim[J+1];
 bool exact;
 int p,w;
 const double*U,*V;
 double bound,T;
 double poly(double a,const double*b,int l)const{
    double x=1.,y=a,r=b[0];
    for(int i=1;i<l;i++){r+=y*b[i];double z=2*a*y-x;x=y;y=z;}
    return r;
 }
 double value(double a)const {
    a=abs(a)*2;
    if(a<1.e-9)return V[w];
    return poly((a-1)/(T-1),V,w);
 }
 double mean[M],fr[M],A[5][M][M],coef[20],q;
 static double val(double t){return abs(t)>1.5?std::copysign(1.,t):t;}
 void init(int R,int N,int E,const double*z,const double*b,const double*f,double Q){
  r=R;n=N;exact=E;q=Q;
  dim[0]=r+1;dim[1]=r;dim[2]=r+2;dim[3]=r;dim[4]=r+(E?1:2);
  for(int j=0;j<=r;j++){mean[j]=b[j];fr[j]=f[j];}
  int l=0;
  for(int j=0;j<=J;j++)for(int u=0;u<dim[j];u++)for(int v=0;v<dim[j];v++)A[j][u][v]=z[l++];
  for(int i=0;i<(E?3:7);i++)coef[i]=z[l++];
 }
 struct Point{
    double x,dg;
    double U[5][M],W[5][M];
    void make(const Fun&f,double a){
      bool tag=abs(a)>1.5;
      x=val(a);
      double h[2*M];
      h[0]=1;h[1]=x;
      for(int i=2;i<=2*f.r;i++)h[i]=2*x*h[i-1]-h[i-2];
      for(int i=0;i<f.r;i++){
         U[0][i]=h[2*i+2]-f.mean[i];
         U[1][i]=U[3][i]=tag?0.:h[2*i+1];
      }
      U[0][f.r]=tag-f.mean[f.r];
      for(int i=0;i<=f.r;i++){
         U[2][i]=h[2*i];
         U[4][i]=f.exact&&tag?f.fr[i]:h[2*i];
      }
      U[2][f.r+1]=U[4][f.r+1]=tag;
      dg=(tag?f.q+f.U[f.p]:f.poly(8*x*x/(f.T*f.T)-1,f.U,f.p))-f.bound;
      double s=1.;
      for(int j=0;j<=J;j++){
        double l=0.;
        for(int i=0;i<f.dim[j];i++){
          double v=0.;
          for(int k=0;k<f.dim[j];k++)v+=f.A[j][i][k]*U[j][k];
          W[j][i]=v;l+=v*U[j][i];
        }
        dg+=l*s;s*=1.-x*x*.25;
      }
      double a0=1.,a1=x*.5;
      for(int k=1;k<=(f.exact?5:13);k++){
          double p=((2*k+14)*x*.5*a1-k*a0)/(k+14);
          if(k%2)dg+=f.coef[k/2]*(p);
          a0=a1;a1=p;
      }
    }
 };
 double K(const Point&a,const Point&b,double c)const {
   double t=.5*c-.25*a.x*b.x;
   double v=(1-.25*a.x*a.x)*(1-.25*b.x*b.x);
   double p[5]={1,t};
   for(int j=1;j<J;j++)p[j+1]=((2*j+13)*t*p[j]-j*v*p[j-1])/(13+j);
   double out=0;
   for(int j=0;j<=J;j++){
     double r0=0.;
     for(int k=0;k<dim[j];k++)r0+=a.U[j][k]*b.W[j][k];
     out+=r0*p[j];
   }
   return out;
 }
 double C(double x,double y,double z)const{
   Point a,b,c;a.make(*this,x);b.make(*this,y);c.make(*this,z);
   return (K(a,b,c.x)+K(b,c,a.x)+K(c,a,b.x)+(a.dg+b.dg+c.dg)/(n-2))/3;
 }
 double apply(const double*w)const {
    double a=w[1],b=w[2];
    if(std::lround(w[0])==0)return C(a,b,w[3]);
    if(std::lround(w[0])==1)return (C(2,a,-b)+C(2,a,a+b)+C(2,b,a+b))/3;
    if(std::lround(w[0])==2)return (value(a)+value(1-a))/12+ (C(2,a,a-1)+.5*(C(2,a,2)+C(2,1-a,2)))/2;
    if(std::lround(w[0])==4)return C(2,2,-2)-q;
    return value(0)/4+(C(2,2,2)+3*C(2,2,0))/4;
 }
};
extern "C" void scores(int r,int n,int e,const double*z,const double*b,const double*f,double q,double bound,double T,int p,int w,const double*u,const double*v,int m,const double*pts,double*out){
 Fun V;
 V.init(r,n,e,z,b,f,q);V.bound=bound;V.T=T;V.p=p;V.w=w;V.U=u;V.V=v;
 for(int i=0;i<m;i++)out[i]=V.apply(pts+i*4);
}
