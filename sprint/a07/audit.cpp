// Second implementation. Schedule transitions only on increases in path cost.
// This uses just the earlier 5/2 moment and the odd-coset norm constraint.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>

using I = std::int64_t;
struct State { int empty=0, one=0; }; // zero marks, exactly one mark

extern "C" int run(int n, int N, int K, int target, int split,
                   const int *x, const int *b, const int *cost, const int *e,
                   const int *table, int *viable){
    std::vector<std::vector<int>> d(n,std::vector<int>(n));
    std::vector<bool> marked(n);
    const I unit = I(K)*K;
    for(int i=0;i<n;++i){
        I a=I(x[i])*x[i];
        marked[i]=a+I(b[i])*b[i]<I(split)*split;
        for(int j=0;j<=i;++j){
            I y=I(x[j])*x[j], sq=std::min(unit,5*unit/2-a-y);
            auto common=[&](int r){return (I(2)*x[r]*x[r]<unit || I(8)*b[r]*b[r]<unit);};
            if(common(i)||common(j)){
                I w=b[i]+b[j];
                sq=std::max(sq,2*unit-w*w);
            }
            I num=(a+y-sq)*100000000,den=I(2)*x[i]*x[j];
            auto p=std::partition_point(table,table+N/2+1,[&](int c){return den*c>=num;});
            int gap=int(p-table)-1;
            assert(gap>0);
            d[i][j]=d[j][i]=gap;
        }
    }

    std::vector<State> queue(n*(N+1));
    auto at=[&](int i,int k)->State&{return queue[k*n+i];};
    int best=0;
    for(int i=0;i<n;++i){
        State &start=at(i,e[i]);
        (marked[i]?start.one:start.empty)=cost[i];
    }
    for(int k=1;k<N;++k)for(int i=0;i<n;++i){
        State &s=at(i,k);
        State last=at(i,k-1);
        s.empty=std::max(s.empty,last.empty);
        s.one=std::max(s.one,last.one);
        if(s.empty==last.empty && s.one==last.one)continue;
        best=std::max({best,s.empty,s.one});
        for(int j=0;j<n;++j){
            int next=std::max(k+d[i][j],e[j]);
            if(next>N-e[j])continue;
            auto &t=at(j,next);
            if(s.empty>last.empty){
                auto &child=marked[j]?t.one:t.empty;
                child=std::max(child,s.empty+cost[j]);
            }
            if(s.one>last.one && !marked[j])t.one=std::max(t.one,s.one+cost[j]);
        }
    }
    if(best>target)for(int i=0;i<n;++i){
        int score=0;
        for(int k=e[i];k<=N-e[i];++k){
            auto a=at(i,k), bstate=at(i,N-k);
            int total=marked[i]?a.one+bstate.one:std::max(a.empty,a.one)+bstate.empty;
            score=std::max(score,total-cost[i]);
        }
        viable[i]=score;
    }
    return best;
}
