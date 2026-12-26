#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdint>
#include <cmath>
using namespace std;
using Z=int64_t;
constexpr int K=8192, N=100000;
constexpr Z L=Z(K)*K, C=1000000000;
const int *cosines,*costs;
int budget,lowpair,lim;
constexpr int M=10;
Z nodes, terminal;
int n;
inline Z sq(Z a){return a*a;}
inline Z divup(Z a,Z b){return (a+b-1)/b;}
struct Box{
 int l[M],r[M];
};
inline int angle(int x,int y,Z d){
 Z v=(sq(x)+sq(y)-d)*C,q=Z(2)*x*y;
 int a=0,b=N/2+1;
 while(a+1<b){
  int m=(a+b)/2;
  if(v<=q*cosines[m])a=m;else b=m;
 }
 return a;
}
inline Z gap(Z x,Z y){
 Z z=7*L/2-x-y;
 return min({L,z/2,z-max(x,y)});
}
#include "sums.hpp"
inline Z upper_w(Z x,Z y,Z c){
 Z S=7*L-rawsum(x)-rawsum(y);
 if(S>=2*L)return K;
 if(S==0 || c<=L)return 0;
 c=min(2*L,c);
 Z w2=2*c<=4*L-S?divup((c-L)*S,2*L-S):L-(2*L-c)*(2*L-S)/S;
 Z b=K;
 if(2*c<=4*L-S)b=divup((c-L)*K*1000,(2*L-S)*377);
 if(sq(b)<=w2)return b;
 Z a=(Z)sqrt((double)w2);
 if(a*a<w2)++a;
 if(a*a<w2)__builtin_trap();
 return a;
}
inline bool impossible(const Box& box,int j0=1,int lo=0,int hi=N,int *lbound=nullptr,int *hbound=nullptr){
 const int *x=box.r;
 Z y[M];
 int g[M][M]{},l[M][M]{};
 for(int i=0;i<n;++i){
  y[i]=sq(x[i]);
  for(int j=0;j<i;++j){
   g[j][i]=g[i][j]=angle(x[i],x[j],gap(y[i],y[j]));
  }
 }
 g[0][j0]=max(g[0][j0],lo);g[j0][0]=max(g[j0][0],N-hi);
 for(int z=0;z<6;++z){
  for(int d=1;d<n;++d){
   for(int i=0;i<n;++i){
    int j=(i+d)%n;
    int a=g[i][j];
    for(int k=1;k<d;++k){
     int r=(i+k)%n;
     a=max(a,l[i][r]+l[r][j]);
    }
    l[i][j]=a;
    if(d==n-1 && a+g[j][i]>N)return true;
   }
  }
  for(int i=0;i<n;++i)for(int j=0;j<i;++j)if(l[i][j]+l[j][i]>N)return true;
  bool any=false;
  for(int k=0;k<n;++k)if(k==0 || 2*y[k]<=L){
   Z w[M]; bool aligned[M];
   for(int i=0;i<n;++i)if(i!=k){
    int e=min(N/2,N-max(l[k][i],l[i][k]));
    Z c=y[k]+y[i]+(-2*Z(x[k])*x[i]*cosines[e]+C)/C;
    if(c<L)return true;
    w[i]=upper_w(y[k],y[i],c);
    aligned[i]=(2*y[i]<=L || 8*sq(w[i])<L);
   }
   for(int i=0;i<n;++i)if(i!=k)for(int j=0;j<i;++j)if(j!=k && (aligned[i]||aligned[j])){
    Z d=2*L-sq(w[i]+w[j]);
    if(d<=gap(y[i],y[j]))continue;
    int a=angle(x[i],x[j],d);
    if(a>min(g[i][j],g[j][i])){
     g[i][j]=max(g[i][j],a);g[j][i]=max(g[j][i],a); any=true;
    }
   }
  }
  if(!any)break;
 }
 if(lbound)*lbound=l[0][j0];
 if(hbound)*hbound=N-l[j0][0];
 return false;
}
int worst=0;
void visit(Box b,int j){
 if(++nodes>lim || terminal>200)return;
 b.l[j]=max({b.l[j],b.l[0],lowpair-b.r[0]});
 b.l[0]=max(b.l[0],lowpair-b.r[j]);
 b.r[0]=min(b.r[0],b.r[j]);
 for(int i=1;i<n;++i)b.r[j]=min(b.r[j],b.r[i]);
 int id=0,sz=-1,v=0;
 for(int i=0;i<n;++i){
  if(i)b.l[i]=max(b.l[i],b.l[j]);
  if(b.l[i]>b.r[i])return;
  int diff=(b.r[i]-b.l[i]);
  if(diff>sz)id=i,sz=diff;
  v+=costs[b.l[i]];
 }
 if(v<=budget)return;
 int L0=0,H0=N;
 if(impossible(b,j,0,N,&L0,&H0))return;
 if(n<=4 && sz<=32){
   int width=sz<=3?80:750;
   bool all=true;
   for(int a=L0;a<=H0;a+=width)if(!impossible(b,j,a,min(a+width,H0))){all=false;break;}
   if(all)return;
 }
 if(sz<=1){
    ++terminal;
    if(v>worst){
      worst=v;
      printf("open %d %d %d",n,j,v-budget);
      for(int i=0;i<n;++i)printf(" %.5f",double(b.l[i])/K);
      puts("");fflush(stdout);
    }
    return;
 }
 int m=(b.r[id]+b.l[id])/2;
 Box a=b;
 a.r[id]=m;
 b.l[id]=m;
 visit(a,j);visit(b,j);
}
extern "C" int check(const int *cs,const int *co,int budget0,int low,int i0,int i1,int maxnodes){
 cosines=cs;costs=co;budget=budget0;lowpair=low;lim=maxnodes;
 int fail=0;
 for(n=i0;n<=i1;++n)for(int j=1;j<=n/2;++j){
  nodes=0;terminal=0;worst=0;
  Box b{};
  for(int i=0;i<n;++i)b.l[i]=K/2,b.r[i]=i?K:5793;
  visit(b,j);
  printf("n=%d t=%d nodes=%ld terminal=%ld\n",n,j,nodes,terminal);fflush(stdout);
  if(nodes>lim || terminal>0)fail++;
 }
 return fail;
}
