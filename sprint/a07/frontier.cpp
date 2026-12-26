#include <algorithm>
#include <vector>
#include <cstdint>
using namespace std;
using i64 = int64_t;
using i32 = int32_t;

extern "C" int run(int n, int N, int K, int target, int split, const int *radius,
        const int *norm, const int *cost, const int *end,
        const int *cs, int *viable){
    const i64 k2=i64(K)*K;
    vector<int> step(n*n),mark(n);
    for(int i=0;i<n;++i){
        i64 x=i64(radius[i])*radius[i];
        mark[i]=x+i64(norm[i])*norm[i]<i64(split)*split;
        for(int j=0;j<=i;++j){
            i64 y=i64(radius[j])*radius[j], a=max(x,y), b=min(x,y);
            i64 d=min(k2,(5*k2)/2-x-y);
            d=max(d,min({k2,(6*k2-2*(x+y))/3,(6*k2-2*(x+y)-a)/2}));
            if(9*a<8*k2)d=max(d,8*k2/9);
            i64 h=i64(norm[i])+norm[j];
            if(2*b<=k2 || 8*i64(min(norm[i],norm[j]))*min(norm[i],norm[j])<k2)d=max(d,2*k2-h*h);
            i64 num=(x+y-d)*100000000,den=i64(2)*radius[i]*radius[j];
            int lo=0,hi=N/2+1;
            while(hi>lo+1){
                int m=(lo+hi)/2;
                if(num<=den*cs[m])lo=m;
                else hi=m;
            }
            if(lo==0)return -1;
            step[i*n+j]=step[j*n+i]=lo;
        }
    }
    vector<i32> f0((N+1)*n),f1((N+1)*n);
    int best=0;
    for(int k=1;k<N;k++){
        for(int i=0;i<n;i++){
            int u=f0[(k-1)*n+i],v=f1[(k-1)*n+i];
            if(end[i]<=min(k,N-k)){
                int p=0,q=0;
                for(int j=0;j<n;j++){
                    int t=max(0,k-step[i*n+j])*n+j;
                    p=max(p,f0[t]);
                    q=max(q,f1[t]);
                }
                if(mark[i])v=max(v,p+cost[i]);
                else{
                    u=max(u,p+cost[i]);
                    v=max(v,q+cost[i]);
                }
            }
            f0[k*n+i]=u;f1[k*n+i]=v;
            best=max(best,v);
        }
    }
    if(best>target)for(int i=0;i<n;i++){
        int high=0;
        for(int k=end[i];k<=N-end[i];++k){
            int v=f1[k*n+i]+(mark[i]?f1:f0)[(N-k)*n+i]-cost[i];
            high=max(high,v);
        }
        viable[i]=high;
    }
    return best;
}
