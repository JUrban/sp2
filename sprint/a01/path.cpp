#include <algorithm>
#include <vector>
#include <cstdint>
using namespace std;
// all permits one marked neighbor, plain permits none.
extern "C" int64_t bound(int n,int N,const int32_t *cost,const int32_t *end,
                        const int32_t *gap,const int32_t *marked){
    vector<int32_t> all((N+1)*n), plain((N+1)*n);
    int32_t best=0;
    for(int k=1;k<N;k++){
        for(int i=0;i<n;i++){
            int32_t a=all[(k-1)*n+i], b=plain[(k-1)*n+i];
            if(end[i]<=min(k,N-k)){
                int32_t p=0, q=0;
                for(int j=0;j<n;j++){
                    int t=max(0,k-gap[i*n+j])*n+j;
                    p=max(p,all[t]);
                    q=max(q,plain[t]);
                }
                if(marked[i]) a=max(a,q+cost[i]);
                else{
                    a=max(a,p+cost[i]);
                    b=max(b,q+cost[i]);
                }
            }
            all[k*n+i]=a;
            plain[k*n+i]=b;
            best=max(best,a);
        }
    }
    return best;
}
