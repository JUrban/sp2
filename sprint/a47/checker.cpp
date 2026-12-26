/* Integer box calculations for checkerboards in 13-16 dimensions. */
#include <algorithm>
#include <array>
#include <cstdio>
#include <vector>
using namespace std;

using List = array<vector<int>,2>;
constexpr int M=64;
constexpr int squared(int a) { return a*a; }
using Box = array<int,16>;
struct Test{
    int dim,cap;
    long long leaves=0, splits=0;
    int peak=0;

    List advance_cost(const List &words, int k, int step) const {
        List ans;
        int threshold=(dim==16?6:7)*M*M/4;
        for(int z=(dim==16?0:-1);z<=1;++z){
            int cost=squared(max({0,k-M*z,M*z-k-step}));
            if(cost>=threshold) continue;
            for(int p: {0,1}){
                for(int c: words[p]) if(c+cost<threshold)
                    ans[(p+z+2)%2].push_back(c+cost);
            }
        }
        return ans;
    }

    void subdivide(const Box& box={}, int step=M/2){
        Box sub{};
        List start{{{0},{}}};
        visit(0,0,box,sub,step,start,start);
    }
    void visit(int i,int previous,const Box& box,Box& sub,int step,
               const List &L,const List &R){
        if(i==dim){
            int count=max(L[0].size(),L[1].size());
            if(dim==16) count+=max(R[0].size(),R[1].size());
            if(count>cap && step>1){
                splits++;
                subdivide(sub,step/2);
            }else{
                leaves++;
                peak=max(count,peak);
            }
            return;
        }
        for(int k: {box[i],box[i]+step}){
            if(k<previous || k>=M/2) continue;
            sub[i]=k;
            auto left=advance_cost(L,k,step);
            auto right=dim==16?advance_cost(R,M/2-k-step,step):List{};
            visit(i+1,k,box,sub,step,left,right);
        }
    }
    bool check(){
        subdivide();
        printf("Dimension %d, leaves %lld, splits %lld, maximum %d\n",
               dim,leaves,splits,peak);
        fflush(stdout);
        return peak<=cap;
    }
};

int main(){
    for(Test t:{Test{13,84},Test{14,92},Test{15,106},Test{16,42}})
        if(!t.check()) return 1;
}
