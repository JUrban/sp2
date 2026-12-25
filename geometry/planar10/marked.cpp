// Integer dynamic program for projected neighbors with a marked subsequence.
// Inputs and the bound N * max(cost) on all sums are checked by check.py.
#include <cstdint>
#include <vector>
#include <algorithm>
using I = std::int64_t;

extern "C" I marked_bound(int N, int n, int K, const I* cost, const I* end,
                          const I* gap, const I* marked) {
    // At (k,i,t) the last bin is at most k, of type i, and the last
    // marked bin is at most k-t. The empty sequence always has cost 0.
    const int stride=n*(K+1);
    std::vector<I> table(N*stride,0);
    for (int k=1; k<N; ++k) {
        for (int i=0; i<n; ++i) {
            I* f=table.data()+k*stride+i*(K+1);
            const I* prev=f-stride;
            for (int t=0; t<=K; ++t) f[t]=prev[std::max(0,t-1)];
            if (k<end[i] || k>N-end[i]) continue;
            const bool mark=marked[k*n+i];
            // If all predecessors are excluded we can still start a chain.
            for (int t=0; t<=(mark?0:K); ++t) f[t]=std::max(f[t],cost[i]);
            for (int j=0; j<n; ++j) {
                const int d=gap[i*n+j];
                if (d>k) continue;
                const I* old=table.data()+(k-d)*stride+j*(K+1);
                if (mark) {
                    f[0]=std::max(f[0],cost[i]+old[std::max(0,K-d)]);
                } else {
                    for (int t=0; t<=K; ++t)
                        f[t]=std::max(f[t],cost[i]+old[std::max(0,t-d)]);
                }
            }
        }
    }
    return *std::max_element(table.end()-stride,table.end());
}
