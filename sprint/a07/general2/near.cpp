#include "envelope.hpp"
#include <cstdio>
#include <unordered_map>
#include <cassert>
using W=__int128;
constexpr int K=8192, B=512, A=100000000, N=1024;
constexpr Z L=Z(K)*K;
inline Z sq(Z a){return a*a;}
inline Z ce(Z a,Z b){return a>=0?(a+b-1)/b:a/b;}
inline Z fl(Z a,Z b){return a>=0?a/b:(a-b+1)/b;}
inline int root(Z x){assert(x>=0);int a=sqrt(double(x));while(sq(a)>x)--a;while(sq(a+1)<=x)++a;return a;}
inline int rt(Z x){int a=root(x);return a+(sq(a)!=x);}
const int *cosines;
int angle(int x,int y,Z d){
 Z v=(sq(x)+sq(y)-d)*A,q=Z(2)*x*y;
 int a=0,b=N/2+1;
 while(a+1<b){int m=(a+b)/2;if(v<=q*cosines[m])a=m;else b=m;}
 return a;
}
struct Range{int a,b;};
int angle(Range x,Range y,Z d){
 return min({angle(x.a,y.a,d),angle(x.a,y.b,d),angle(x.b,y.a,d),angle(x.b,y.b,d)});
}
int tau(int g){return K/2-root(L/2-sq(g));}
int sgncos(int a,int b){
 if(a<=N/2 && b>=N/2)return -A;
 return min(cosines[max(a,0)],cosines[min(b,N)]);
}
Z opp(Range g,int x,int X,int co,int e0){
 Z u=max(sq(g.a)-fl(2*Z(g.a)*(co>0?x:X)*co,A),sq(g.b)-fl(2*Z(g.b)*(co>0?x:X)*co,A));
 int e=min(tau(g.b),e0);
 return u-L/4+min(min(2*Z(K)*tau(g.b)+sq(tau(g.b)),ce(265*Z(K)*e,100)+sq(e)),2*Z(e)*rt(max(Z(0),2*L-sq(x)-u)));
}
unordered_map<int,int> tab;
Z env(Z u,Z v){
 int i=ce(u*B,L),j=ce(v*B,L);
 if(i>j)swap(i,j);
 int key=i*8192+j;
 auto r=tab.find(key);
 if(r!=tab.end())return r->second;
 Z s=Envelope<B>::calc(2*i,2*j)*(L/(4*B*B));
 tab[key]=s;
 return s;
}
#include "short.hpp"
struct Lens{
 int h;const int *c;const int *sector;
 Range r[140];
 int m,n;
 int step[140][140];
 Z err[140];
 int cut(int x,int g,int j){
    if(j>=N/2 || x>=h)return 0;
    Z co=cosines[j], cp=min(Z(A),co+1);
    Z prod=(sq(h)-sq(x))*(sq(h)-sq(g));
    Z bound=sq(h)*co-Z(A)*x*g;
    if(bound>=0 && W(bound)*bound>=W(prod)*A*A)return max(0,c[x]-1);
    Z q=sq(h)*cp-Z(A)*x*g;
    if(q<0 && W(q)*q>=W(prod)*A*A)return 0;
    if(j==0 || q>=0 && W(q)*q>=W(prod)*A*A)return 0;
    Z num=2*Z(A)*x*g-(sq(x)+sq(g))*cp;
    Z si=cosines[abs(N/4-j)]+(num>0);
    if(si<=0)return 0;
    Z growth=Z((W(num)*A)/(8*L*si))-1;
    return max(Z(0),Z((c[x]+c[g])/2)-1-sector[j]+growth);
 }
 int loss(int x,int g,int t,int i,int w){
    return max(0,c[x]-cut(x,g,i+1)-cut(x,t,w-i));
 }
 void init(int maxx,const int *cost,const int *sec){
    h=maxx;c=cost;sector=sec;
    m=0;
    for(int x=K;x<h;){
       int y=min(h,x+K/128);
       Z d=8*L-7*sq(y);
       int a=d>=0?min(K/8,int(ce(K-root(d),7))):K/8;
       r[m]={x,y};err[m++]=rt(7*sq(a));
       x=y;
    }
    n=m;
    int longer[]={0,1,2,4,8,12,16};
    for(int i=0;i<7;i++)for(int j=0;j<7;++j){
       r[n]={min(h,K+longer[i]*K/256),i==6?h:min(h,K+longer[i+1]*K/256)};err[n++]=rt(L+L*j/8);
    }
    int bnds[]={48,54,55,56,57,58,59,60,61,62,63,64};
    for(int i=0;i<11;i++)for(int j=0;j<7;++j){
       r[n]={bnds[i]*K/64,bnds[i+1]*K/64};err[n++]=rt(L+L*j/8);
    }
    assert(n<=140);
    for(int i=0;i<n;++i)for(int j=0;j<n;++j){
       Z d=L/4;
       if(i<m || j<m)d=max(d,2*L-sq(err[i]+err[j]));
       if(i>=m && j>=m){
          Z a=esum(r[i].b),b=esum(r[j].b);
          Z cut=(i>=m+49 && j>=m+49)?L:L/2;
          d=max(d,min(cut,(a+b-3*L)/2));
          if(i>=m+49 && j>=m+49){
             Z x=sq(r[i].b),y=sq(r[j].b),z=7*L/2-x-y;
             d=max(d,min({L,z/2,z-max(x,y)}));
          }
          Z z=max(Z(0),4*L-a-b);
          d=max(d,min((8*L*L-sq(2*L+z))/(7*L),L/2-ce(sq(z),L)));
       }
       step[i][j]=angle(r[i],r[j],d);
       assert(step[i][j]>0);
    }
 }
 int choice(int j,Z a,Z b,int X){
    Z top=min(7*L/4,sq(X)+max(a,b));
    int lo=j,hi=j+6;
    while(lo<hi){
       int k=(lo+hi)/2;
       Z threshold=sq(err[k]), Y=2*L-threshold, e=sq(X)-Y;
       if(top<=threshold || Y<env(a+e,b+e))hi=k;
       else lo=k+1;
    }
    return hi;
 }
 int skip(int g){
    int lo=0,hi=N/4;
    Z prod=(sq(h)-sq(K))*(sq(h)-sq(g));
    while(lo+1<hi){
       int j=(lo+hi)/2;
       Z b=sq(h)*cosines[j]-Z(A)*K*g;
       if(b>=0 && W(b)*b>=W(prod)*A*A)lo=j;
       else hi=j;
    }
    return lo;
 }
 int value(Range g,Range t,int lo,int hi,int debug=0){
    int e=min(tau(g.b)+tau(t.b),odd(g.b,t.b,pairmax(g.b,t.b,sgncos(lo,hi))));
    int f[N+2][140]{};int best=0;
    int a0=angle(g,{K/2,K},L),b0=angle(t,{K/2,K},L);
    int leftskip=min(a0-1,skip(g.b)),rightskip=min(b0-1,skip(t.b));
    int seen[140],last=0;
    for(int i=leftskip;i<hi-rightskip;++i){
       int costs[140]{};
       for(int j=0;j<m;++j)costs[j]=loss(r[j].a,g.b,t.b,i,hi);
       int u=sgncos(i,i+1),v=sgncos(lo-i-1,hi-i);
       int x=(a0>i+1 || b0>hi-i)?K:K/2;
       for(int k=0;k<4;++k){
          Z a=opp(g,x,h,u,e+tau(t.b)),b=opp(t,x,h,v,e+tau(g.b));
          int y=root(env(a,b));
          if(y<=x)break;
          x=y;
          if(x>=h)break;
       }
       if(x<h && shortok(g.b,t.b,u,v,e,h)){
          int l0=x-1,r1=h;
          while(l0+1<r1){
             int y=(l0+r1)/2;
             if(shortok(g.b,t.b,u,v,e,y))r1=y;
             else l0=y;
          }
          x=max(x,l0);
          int left=x-1,right=h;
          for(int k=0;k<8 && left+1<right;++k){
             int y=(left+right)/2;
             if(sq(y)<env(opp(g,x,y,u,e+tau(t.b)),opp(t,x,y,v,e+tau(g.b))))left=y;
             else right=y;
          }
          x=max(x,left);
          int y=max(x,K);
          for(int j=m;j<m+49;j+=7)if(y<r[j].b){
             int X=max(y,r[j].a),Y=r[j].b;
             int k=choice(j,opp(g,X,Y,u,e+tau(t.b)),opp(t,X,Y,v,e+tau(g.b)),Y);
             costs[k]=loss(X,g.b,t.b,i,hi);
          }
          if(x<K && shortok(g.b,t.b,u,v,e,K)){
             int l=x-1,r0=K;
             while(l+1<r0){
                int y=(l+r0)/2;
                if(shortok(g.b,t.b,u,v,e,y))r0=y;
                else l=y;
             }
             x=l;
             if(x<3*K/4)return -A;
             for(int j=m+49;j<n;j+=7)if(x<r[j].b){
                int y=max(x,r[j].a),B=r[j].b;
                int k=choice(j,opp(g,y,B,u,e+tau(t.b)),opp(t,y,B,v,e+tau(g.b)),B);
                costs[k]=loss(y,g.b,t.b,i,hi);
             }
          }
       }
       for(int j=0;j<n;++j){
          int u=f[i][j];
          if(costs[j]>0){
             int b=0;
             for(int ix=0;ix<last;++ix){
               int k=seen[ix];
               if(step[j][k]<=i)b=max(b,f[i+1-step[j][k]][k]);
             }
             if(!u)seen[last++]=j;
             u=max(u,b+costs[j]);
             best=max(best,u);
          }
          f[i+1][j]=u;
       }
    }
    int base=sector[lo]-1-(c[g.a]+c[t.a]+1)/2;
    if(debug)printf("D=%.4f base=%.7f loss=%.7f -> %.7f ",double(h)/(2*K),double(base)/A,double(best)/A,double(base-best)/A);
    return base-best;
 }
};
Lens lenses[12];int countLens;
extern "C" void init(const int *cs,int l,const int *xs,const int *co,const int *se){
 cosines=cs;countLens=l;
 for(int i=0;i<l;++i)lenses[i].init(xs[i],co+2*K*i,se+(N+1)*i);
}
extern "C" int test(int g,int G,int t,int T,int w,int W,int debug){
 int total=0;
 for(int a=0;a<2;++a){
    int v=-A;
    for(int i=0;i<countLens;++i){
       int val=lenses[i].value({g,G},{t,T},a?N-W:w,a?N-w:W,debug);
       v=max(v,val);
    }
    total+=v;
    if(debug)puts("");
 }
 return total;
}
struct Solve{
 int p,gap,done=0,stuck=0,limit=400000,low=1000000000;
 Z calls=0;
 int score(Range a, Range b, int lo,int hi){
    int u[12]={},v[12]={};
    int best=-2*A;
    // Lenses in priority order, combine angular dependence exactly.
    for(int i=0;i<countLens;++i){
       u[i]=lenses[i].value(a,b,lo,hi);
       v[i]=lenses[i].value(a,b,N-hi,N-lo);
       calls+=2;
       for(int l=0;l<=i;++l)for(int r=0;r<=i;++r)if(max(l,r)==i){
          int d=hi-lo;
          int carry=min(lenses[l].sector[d],lenses[r].sector[d])-1;
          best=max(best,u[l]+v[r]+carry);
       }
       if(best>=p)break;
    }
    return best;
 }
 int minrad(int g,int c){
    int lo=K/2,hi=5*K/8;
    while(lo<hi){
       int z=(lo+hi)/2;
       if(pairmax(g,z,c)<L)lo=z+1;
       else hi=z;
    }
    return max(K/2,lo-1);
 }
 void visit(Range a,Range b,int lo,int hi){
    if(done+stuck>=limit || stuck>2000)return;
    for(int it=0;it<2;++it){
      a.a=max(a.a,minrad(b.b,cosines[hi]));
      b.a=max({b.a,a.a,minrad(a.b,cosines[hi])});
      a.b=min({a.b,b.b,gap-b.a});
      b.b=min(b.b,gap-a.a);
      if(a.a>a.b || b.a>b.b)return;
      lo=max({lo,angle(a.b,b.b,L),angle(a.a,gap-a.a,L)});
      if(lo>hi)return;
    }
    int x=a.b-a.a,y=b.b-b.a,z=hi-lo;
    int val=score(a,b,lo,hi);
    if(val>=p){
       ++done;
       if(!(done%1000))printf("pass %d, unresolved %d, calls %ld\n",done,stuck,calls),fflush(stdout);
       return;
    }
    if(x<=1 && y<=1 && z<=1){
       ++stuck;
       if(val<low){
          low=val;
          printf("open %d %d %d %d %d %d %d\n",a.a,a.b,b.a,b.b,lo,hi,val);
          fflush(stdout);
       }
       return;
    }
    if(z>1 && (14*z>=max(x,y) || max(x,y)<=1)){
       int m=(lo+hi)/2;
       visit(a,b,lo,m);visit(a,b,m,hi);
    }else if(x>=y && x>1){
       int m=(a.a+a.b)/2;
       visit({a.a,m},b,lo,hi);visit({m,a.b},b,lo,hi);
    }else{
       int m=(b.a+b.b)/2;
       visit(a,{b.a,m},lo,hi);visit(a,{m,b.b},lo,hi);
    }
 }
};
extern "C" int check(int target,int pair,int stop,int first,int last){
 Solve run;
 run.p=target; run.gap=pair;run.limit=stop;
 run.visit({first,last},{first,pair-first},N/3,N/2);
 printf("total %d unresolved %d calls %ld table %lu\n",run.done,run.stuck,run.calls,tab.size());
 return (run.stuck>0 || run.done>=stop);
}
