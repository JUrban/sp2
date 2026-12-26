#pragma once
#include <algorithm>
#include <cstdint>
#include <vector>
#include <cmath>
using namespace std;
using Z=int64_t;
// Enclose min max(1+2M,S-2m-U,S-V)-Q for M>=1/8, U<=V.
template<int B> struct Envelope{
 static constexpr int F=2*B;
 struct Point{
    int a[7],b,c;
    void put(int m,int M,int k,int mode,int h){
       for(int i=0;i<7;++i)a[i]=(i<k?M:m);
       b=F+2*M;
       c=k*M+(7-k)*m-(mode?2*m:0)-h;
    }
 };
 static Z calc(int u,int v){
    if(u>v)swap(u,v);
    int r=min(F/2,(v-u)/2);
    Z ans=4LL*F*F;
    for(int mode=0;mode<2;++mode){
       if(!mode && v-u>F)continue;
       int l=mode?0:r,h=mode?r:F/2,w=mode?u:v;
       Point p[32];int n=0;
       // vertices with m=l or h and M=max(m,1/8) or 1/2
       for(int m:{l,h}){
          int start=max(m,F/8);
          for(int M:{start,F/2}){
             if(M==m){p[n++].put(m,M,7,mode,w);continue;}
             for(int k=1;k<=6;++k)p[n++].put(m,M,k,mode,w);
          }
       }
       if(l<F/8 && h>F/8)p[n++].put(F/8,F/8,7,mode,w);
       for(int i=0;i<n;++i){
          const Point& x=p[i];
          Z f=Z(max(x.b,x.c))*F;
          for(int k=0;k<7;++k)f-=x.a[k]*x.a[k];
          ans=min(ans,f);
          int d=x.b-x.c;
          if(d<=0)continue;
          for(int j=0;j<n;++j){
             const Point& y=p[j];
             int e=y.c-y.b;
             if(e<=0)continue;
             Z g=Z(e*x.b+d*y.b)*F*(d+e);
             for(int k=0;k<7;++k){
               Z a=e*x.a[k]+d*y.a[k];g-=a*a;
             }
             if(g<ans*(d+e)*(d+e))ans=g/((d+e)*(d+e));
          }
       }
    }
    return ans;
 }
};
