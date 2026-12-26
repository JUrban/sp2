// Integer verification for triple.md. Compile with c++ -std=c++17 -O3.
// Vertices are in units of 1/D. Costs are in units of 1/(2 D^2).
// First 27 entries test the objective for a fixed choice of cosets.
// The last four test the sum and the three pairwise lower constraints.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <vector>

using namespace std;
using ll=long long;
constexpr int G=8,D=3*G,K=31,M=2*D*D,T=9*M;
using P=array<int,3>;
using Val=array<int,K>;
using Cell=array<P,4>;
int circ(int x){ x=(x+8*D)%(2*D); return min(x,2*D-x); }
Val eval(P a){
    Val q{}; int p[3][3];
    for(int i=0;i<3;i++){
        int d=circ(a[(i+1)%3]-a[(i+2)%3]);
        q[27]+= d*(d+D);
        q[28+i]=d*(d+D);
        for(int r=0;r<3;r++) {
            d=circ(a[i]+2*G*r);
            p[i][r]=2*d*d;
        }
    }
    for(int i=0;i<27;i++)q[i]=q[27]+p[0][i%3]+p[1][i/3%3]+p[2][i/9];
    return q;
}
Val target(){
    Val v;
    for(int i=0;i<27;i++)v[i]=T;
    v[27]=16*M/3;
    for(int i=28;i<31;i++)v[i]=M/2;
    return v;
}
const Val C=target();
struct Data {
    Cell vs;
    array<Val,4> f;
    Val hi{};
    Data(const Cell &w):vs(w) {
        for(int i=0;i<4;i++){
            f[i]=eval(vs[i]);
            for(int j=0;j<K;j++) hi[j]=max(hi[j],f[i][j]);
        }
    }
};
using Prod=array<const Data*,3>;
int choose(const Prod &a) {
    int m=100*M, b=0;
    for(int i=0;i<K;i++){
        int t=a[0]->hi[i]+a[1]->hi[i]+a[2]->hi[i]-C[i];
        if(t<=0)return -1;
        if(t<m)m=t,b=i;
    }
    return b;
}
ll freq[51]={},total=0;
bool play(const Prod &a,int first,int limit){
    // Accumulate positive linear combinations of inequalities.
    int v[3][4]={}; Val sum{}; int accum=0;
    for(int r=1;r<=limit;r++){
        accum-=C[first];
        int b[3];
        for(int k=0;k<3;k++){
            int big=-1000000000,id=0;
            for(int h=0;h<4;h++){
                int x=v[k][h]+=a[k]->f[h][first];
                if(x>big)big=x,id=h;
            }
            accum+=big;
            b[k]=id;
            for(int h=0;h<4;h++) v[k][h]-=big;
        }
        if(accum<=0){freq[r]++;return true;}
        int m=1000000000;
        auto&u=a[0]->f[b[0]];auto&w=a[1]->f[b[1]];auto&y=a[2]->f[b[2]];
        for(int j=0;j<K;j++){
            int x=sum[j]+=u[j]+w[j]+y[j]-C[j];
            if(x<m)m=x,first=j;
        }
        if(m>0) return false;
    }
    return false;
}
int splits=0, maxdepth=0;
void prove(Prod a,int depth=0){
    if(depth>8){cerr<<"Depth limit"<<endl;exit(1);}
    int t=choose(a);
    if(t<0){freq[0]++;return;}
    if(play(a,t,50))return;
    int big=-1,h=-1,u=-1,v=-1;
    for(int k=0;k<3;k++)for(int x=0;x<4;x++)for(int y=x+1;y<4;y++){
        int d=0;
        for(int i=0;i<3;i++){int z=a[k]->vs[x][i]-a[k]->vs[y][i];d+=z*z;}
        if(d>big)big=d,h=k,u=x,v=y;
    }
    P mid{};
    for(int i=0;i<3;i++){
        int s=a[h]->vs[u][i]+a[h]->vs[v][i];
        if(s%2){cerr<<"Nonintegral split"<<endl;exit(1);}
        mid[i]=s/2;
    }
    maxdepth=max(maxdepth,depth+1);
    splits++;
    auto v0=a[h]->vs;
    for(int x:{u,v}){
        Cell w=v0;
        w[x]=mid;
        Data b(w);a[h]=&b; prove(a,depth+1);
    }
}

int main(){
    vector<Data> cells;
    for(int x=0;x<216;x++){
        P p{0,1,2};
        do{
            Cell c{};
            c[0]={G*(x%6),G*((x/6)%6),G*(x/36)};
            for(int i=1;i<=3;i++){
                c[i]=c[i-1];
                c[i][p[i-1]]+=G;
            }
            Data w(c);
            if(w.hi[27]>2*M)return 1;
            if(w.hi[27]>4*M/3)cells.push_back(w);
        }while(next_permutation(p.begin(),p.end()));
    }
    int n=cells.size();
    if(n!=864)return 1;
    for(int i=0;i<n;i++){
        for(int j=i;j<n;j++)for(int k=j;k<n;k++){
            total++;
            Prod a{&cells[i],&cells[j],&cells[k]};
            prove(a);
        }
    }
    for(int i=0;i<51;i++)if(freq[i])cout<<i<<" "<<freq[i]<<"\n";
    cout<<"TOTAL "<<total<<endl;
    cout<<"splits "<<splits<<" maxdepth "<<maxdepth<<endl;
    if(total!=ll(n)*(n+1)*(n+2)/6)return 1;
    ll leaves=0;
    for(auto count:freq)leaves+=count;
    if(leaves!=total+splits)return 1;
    cout<<"PASS "<<leaves<<" leaves"<<endl;
}
