#include <cmath>
extern "C" double evaluate(const double *x,const double *K, double c,double *g) {
 double y[3][D+1],dy[3][D+1];
 for(int i=0;i<3;i++){
  g[i]=0; y[i][0]=1;dy[i][0]=0;
  y[i][1]=(2*x[i]+1-c)/(1+c);dy[i][1]=2/(1+c);
  for(int j=2;j<=D;j++){
   y[i][j]=2*y[i][1]*y[i][j-1]-y[i][j-2];
   dy[i][j]=2*(dy[i][1]*y[i][j-1]+y[i][1]*dy[i][j-1])-dy[i][j-2];
  }
 }
 double val=0;
 for(int i=0;i<3;i++){
  int j=(i+1)%3,l=(i+2)%3; const double *M=K;
  double u=x[i], v=x[j], t=x[l];
  double h=1,a=0,b=0,e=0,H=0,A=0,B=0,E=0;
  for(int k=0;k<=KMAX;k++){
   double P=0,U=0,V=0;
   for(int r=0;r<=D-k;r++){
    double R=0,S=0;
    for(int s=0;s<=D-k;s++,M++){
     R+=(*M)*y[j][s]; S+=(*M)*dy[j][s];
    }
    P+=R*y[i][r]; U+=R*dy[i][r]; V+=S*y[i][r];
   }
   val+=h*P;g[i]+=a*P+h*U;g[j]+=b*P+h*V;g[l]+=e*P;
   double z=(2.*k+N-3)/(k+N-3), r=z*(t-u*v), s=(1-z)*(1-u*u)*(1-v*v);
   double hh=r*h+s*H, aa=r*a+s*A-z*v*h-2*(1-z)*u*(1-v*v)*H;
   double bb=r*b+s*B-z*u*h-2*(1-z)*v*(1-u*u)*H, ee=r*e+s*E+z*h;
   H=h;A=a;B=b;E=e;h=hh;a=aa;b=bb;e=ee;
  }
 }
 return val;
}
extern "C" void grid(int m,const double *x,const double *K,double c,double *out) {
 double g[3];
 for(int i=0;i<m;i++)out[i]=evaluate(x+3*i,K,c,g);
}
