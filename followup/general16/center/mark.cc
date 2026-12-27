#include <cmath>
#include <algorithm>
struct Test {
 int d,p,k,n;
 double beta,tau;
 const double *M,*a,*z;
 double lo(int i)const{return 1.-i*beta*.25;}
 double top(int i)const{return 2.-(2-i)*beta*.25;}
 double len(int i,double x)const{return lo(i)+(top(i)-lo(i))*x;}
 double rho(double x,int i)const{double r=std::max(0.,1.-(x-top(i))/tau);return r*r;}
 double price(int i,double x)const{
   double u=std::max(0.,1+(x-top(i))/tau),b[20];
   b[0]=0;
   for(int j=1;j<=n;j++)b[j]=a[i*(3+n)+2+j];
   for(int h=n;h>=1;h--)for(int j=0;j<h;j++)b[j]+=(b[j+1]-b[j])*u;
   return b[0];
 }
 double H(int i,double t)const {
    double prev=0.,cur=1.,v=0.;const double* Z=z+i*(d+1);
    for(int j=0;j<=d;j++){
       v+=Z[j]*cur;double w=((2*j+8-16*t)*cur-j*prev)/(j+8.);
       prev=cur;cur=w;
    }
    return v*131070*std::exp(-8*t);
 }
 void pol(double x,double *v)const{
   v[0]=1;v[1]=2*x-1;for(int j=2;j<k;j++)v[j]=2*v[1]*v[j-1]-v[j-2];
 }

 struct Q {
  double c=0.,a=0.,b=0.,d=0.;
  // c + a*x*x + b*y*y + d*x*y
  double best(double hx,double hy,double hz,double* sol)const{
    double top=0,xx=0,yy=0;
    auto edge=[&](double x,double y){
       double v=a*x*x+b*y*y+d*x*y;
       if(v>top){top=v;xx=x;yy=y;}
    };
    // Symmetry under simultaneous negation permits using three edges.
    auto peak=[&](double l,double h,double q,double r,auto F){
       if(l>h)return;
       F(l);F(h);
       if(q<0){double t=-r/(2*q); if(t>l && t<h)F(t);}
    };
    peak(std::max(-hy,-hz-hx),std::min(hy,hz-hx),b,d*hx,[&](double y){edge(hx,y);});
    peak(std::max(-hx,-hz-hy),std::min(hx,hz-hy),a,d*hy,[&](double x){edge(x,hy);});
    if(hz<=hx+hy)peak(std::max(-hx,hz-hy),std::min(hx,hz+hy),a+b-d,(d-2*b)*hz,[&](double x){edge(x,hz-x);});
    if(sol){sol[0]=xx;sol[1]=yy;}
    return c+top;
  }
 };
 double bound(int i,double r)const{
    return std::min(std::sqrt(r),i?(r-lo(i))/std::sqrt(beta):r/(2*std::sqrt(beta)));
 }
 int e;
 Q term(int i,int h,double x,double y,double zz,bool small)const{
    int o=i^h;double r=len(i,x),s=len(h,y);
    double v=small?len(o,zz):top(o)+zz*(r+s-top(o)), b=2*(r+s)-v;
    // Signed lengths X,Y represent the two inputs. The third is -(X+Y).
    double u=(1-x)*(1-y);
    double t=(v-r-s)/(2*std::sqrt(r*s));
    int l0=k+e;
    const double* m=M+(2*i+h)*(p+1)*l0*l0;
    double X[24],Y[24];pol(x,X);pol(y,Y);
    for(int q=0;q<e;q++){X[k+q]=X[q];Y[k+q]=Y[q];}
    double prev=0.,cur=1.;
    Q f;
    for(int j=0;j<=2*p;j++){
       if(!(j&1)){
           double A=0.,B=0.,D=0.,J=0.;
           for(int l=0;l<l0;l++){
               double g=0.,g1=0.;
               for(int k0=0;k0<k;k0++)g+=*m++*Y[k0];
               for(int k0=k;k0<l0;k0++)g1+=*m++*Y[k0];
               if(l<k){J+=X[l]*g;B+=X[l]*g1;}
               else {A+=X[l]*g;D+=X[l]*g1;}
           }
           f.c+=J*cur;f.a+=A*cur;f.b+=B*cur;f.d+=D*cur*t;
       }
       double w=((2*j+14)*t*cur-j*prev)/(j+14.);
       prev=cur;cur=w;
    }
    f.a/=r;f.b/=s;f.d/=std::sqrt(r*s);
    if(small){
       f.c=f.c*u+H(o,b)-rho(b,o)*price(o,v);
       f.a*=u;f.b*=u;f.d*=u;
    }else f.c+=rho(v,o)*rho(b,o)*a[o*(n+3)+2]/std::max(.05,u);
    return f;
 }
 double eval(int j,double x,double y,double zz,double* sol)const{
    if(j>=2){
       int i=j==4,h=j>=3;
       Q g=term(i,h,x,y,zz,false);
       return g.best(bound(i,len(i,x)),bound(h,len(h,y)),10,sol);
    }
    Q f=term(j,j,x,y,zz,true),g=term(j,0,y,zz,x,true),h=term(0,j,zz,x,y,true);
    // g(y,-x-y): b x²+(a+b-d)y²+(2b-d)xy
    f.c+=g.c+h.c;
    f.a+=g.b+(h.a+h.b-h.d);
    f.b+=g.a+g.b-g.d+h.a;
    f.d+=2*(g.b+h.a)-g.d-h.d;
    return f.best(bound(j,len(j,x)),bound(j,len(j,y)),bound(0,len(0,zz)),sol);
 }
};
extern "C" void scan(int d,int p,int k,int n,int j,double beta,double tau,
 const double* M,const double* a,const double* z,int size,const double* x,double* out,int e,double *sol){
 Test F={d,p,k,n,beta,tau,M,a,z,e};
 for(int h=0;h<size;h++,x+=3)out[h]=F.eval(j,x[0],x[1],x[2],sol+2*h);
}
