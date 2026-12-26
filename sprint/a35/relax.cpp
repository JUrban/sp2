// Fast numerical trials only. Projected block relaxation along the first coordinate.
#include <vector>
#include <cmath>
#include <cstdio>
#include <algorithm>
using std::vector;
using std::max;
using std::min;
extern "C" int relax(int n, int N, int *rows, int *index, double *weight,
                     int *layer, double *b, double *z, int maxit,
                     double g, double momentum, int debug) {
 vector<double> al(N+1),be(N+1),prev(z,z+N),y(N),x(N),up(N);
 vector<int> iu,iv;
 vector<double> w;
 for(int i=0;i<N;i++) {
   for(int l=rows[i]; l<rows[i+1];l++){
     int j=index[l];
     if(j<=i)continue;
     if(layer[i]==layer[j])up[i]=weight[l];
     else {iu.push_back(i);iv.push_back(j);w.push_back(weight[l]);}
   }
 }
 int ne=w.size();
 double best=-1e30;
 vector<double> champ(z,z+N);
 for(int t=0;t<maxit;t++){
   // extrapolate and normalize
   double norm=0.,beta=t<3?0.:momentum;
   for(int i=0;i<N;i++) {
     double val=max(0.,z[i]+beta*(z[i]-prev[i]));
     y[i]=val; norm+=val*val;
   }
   norm=1./sqrt(norm);
   for(int i=0;i<N;i++)y[i]*=norm;
   std::fill(x.begin(),x.end(),0.);
   for(int l=0;l<ne;l++) {
     int i=iu[l],j=iv[l];
     x[i]+=y[j]*w[l];
     x[j]+=y[i]*w[l];
   }
   double lam=0.,cost=0.;
   for(int i=0;i<N-1;i++){
     lam+=y[i]*(2*up[i]*y[i+1]+x[i]);cost+=y[i]*b[i];
   }
   lam+=y[N-1]*x[N-1];cost+=y[N-1]*b[N-1];
   double s=lam-g*cost;
   double score=-2*log(cost)-n*.5*log(1-lam);
   if(cost>0&&score>best) {best=score;champ=y;}
   if(debug>0&&(t%debug==0||t==maxit-1))
     printf("%d lam %.14f cost %.8f ratio %.6f score %.9f\n",t,lam,cost,n*.5*g*cost/(1-lam),score);
   double reg=0.;
   for(int attempt=0;;attempt++){
     double p=0.,q=0.,e=0.;
     bool ok=true;
     for(int i=0;i<N;i++){
       double diag=s+reg-e*p;
       if(diag<=.02) { ok=false;break; }
       double inv=1./diag;
       p=up[i]*inv;
       q=(x[i]+reg*y[i]-g*b[i]+e*q)*inv;
       al[i]=p;be[i]=q;e=up[i];
     }
     if(ok)break;
     reg=reg==0.?1e-4:reg*2.;
     if(attempt>16)return -1;
   }
   double norm2=0.,f=0.;
   for(int i=N-1;i>=0;i--){
      f=max(0.,be[i]+al[i]*f);
      double value=.5*(f+y[i]);
      x[i]=value; norm2+=value*value;
   }
   double inv=1./sqrt(norm2);
   for(int i=0;i<N;i++){
      prev[i]=z[i];
      z[i]=x[i]*inv;
   }
 }
 std::copy(champ.begin(),champ.end(),z);
 return 0;
}
