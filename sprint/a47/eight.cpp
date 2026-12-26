/* Integer box calculations for E8 and E8 layers over E8/sqrt(2). */
#include <algorithm>
#include <array>
#include <cstdio>
#include <vector>
using namespace std;
using List = array<vector<int>,2>;
constexpr int M=256;
constexpr int scale=256;
constexpr int squared(int a) { return a*a; }
constexpr int step = M*M/scale;
constexpr int last = 3*scale/2;
static_assert(scale*step == M*M);
long long cells=0, splits=0, corner=0;
array<int,last+1> fiber{};
int top=0;
List advance_cost(const List &words, int k, int width, int shift, int threshold){
    List ans;
    for(int z=-2; z<=2; ++z){
        int pt=z*M + shift;
        int cost=squared(max({0,k-pt,pt-k-width}));
        for(int p: {0,1}){
            for(int c: words[p]) if(c+cost<threshold)
                ans[(p+z+2)%2].push_back(c+cost);
        }
    }
    return ans;
}

void profile(const List &L, const List &R){
    auto histogram=[](const vector<int> &w){
        array<int,last+1> a{};
        for(int c:w) a[c/step+1]++;
        for(int j=1;j<=last;j++) a[j]+=a[j-1];
        return a;
    };
    auto a=histogram(L[0]), b=histogram(R[0]), c=histogram(R[1]);
    for(int j=1;j<=last;j++) fiber[j]=max(fiber[j],a[j]+max(b[j],c[j]));
    cells++;
}
struct Search{
    using Box=array<int,8>;
    bool layer;
    int threshold;
    Search(bool layers):layer(layers),threshold(last*step*(layers?2:1)){}
    void start(int width,const Box &parent={}){
        List lists{{{0},{}}};
        Box box{};
        visit(0,M-width,0,0,lists,lists,width,parent,box);
    }
    void visit(int i,int previous,int total,int hi,const List& L,const List& R,
               int width,const Box &parent,Box &box){
        if(i==8){
            if(!layer){
                profile(L,R);
                return;
            }
            int D=0;
            for(int j=0;j<8;j++){
                int p=M*(j==0?5:1)/8;
                D+=max(squared(box[j]-p),squared(box[j]+width-p));
            }
            if(1024*D<=M*M){ corner++; return; }
            if(25*hi<=M*M){
                corner++;
                return;
            }
            auto score=[](const vector<int> &w){
                int sum=0;
                for(int c:w) sum+=fiber[last-c/(2*step)];
                return sum;
            };
            int bound=score(L[0])+max(score(R[0]),score(R[1]));
            if(bound>676 && width>1){
                splits++;
                start(width/2,box);
                return;
            }
            cells++;
            top=max(top,bound);
            return;
        }
        int begin=width==8?0:parent[i];
        int end=width==8?previous:min(previous,parent[i]+width);
        for(int k=begin;k<=end;k+=width){
            if(i==1 && box[0]+k>M) continue;
            if(i==7 && total-k>box[0]+2*width) continue;
            if(i>=1 && i<7 && total>box[0]+2*width) continue;
            auto left=advance_cost(L,k,width,0,threshold);
            auto right=advance_cost(R,k,width,M/2,threshold);
            if(i==7 && total+k>box[0]+width) right[1].clear();
            int dist= i==0?squared(M-k):hi+squared(k+width);
            box[i]=k;
            visit(i+1,k,(i==0?0:total+k),dist,left,right,width,parent,box);
        }
    }
};

int main(){
    Search(false).start(8);
    for(int j=1;j<=scale;j++)
        fiber[j]=min(fiber[j],j==scale?9:min(9,(scale-1)/(scale-j)));
    for(int j=1;j<=last;j++)if(fiber[j]<fiber[j-1])return 1;
    if(fiber[303]>16 || fiber[328]>32) return 1;
    printf("E8 cases %lld. Caps from 257/256 to 384/256\n",cells);
    for(int j=scale+1;j<=last;j++)printf("%s%d",j==scale+1?"":" ",fiber[j]);
    printf("\n");fflush(stdout);
    cells=0;
    Search(true).start(8);
    printf("Layered cases %lld, splits %lld, corner %lld, other maximum %d\n",
           cells,splits,corner,top);
    return top<=676?0:1;
}
