// Check positive Bernstein coefficients on a simplex by adaptive edge subdivision.
// The input gives a lower bound for each coefficient, on one common positive scale.
// Signed C++20 right shifts give the floor of division by a power of two.
#include <cstdint>
#include <vector>
#include <array>
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <cmath>
#include <map>
#include <string>
using namespace std;
using Z=int64_t;
using Pt=array<double,4>;
using Vec=array<Pt,4>;
using Key=array<int,4>;
struct Verify {
    int m,d,n,deep=0;
    long long leaves=0;
    vector<Key> ix;
    map<Key,int> pos;
    int ends[4];
    vector<vector<int>> chains[4][4];
    int minhead=0;
    Z minimum=int64_t(1)<<62;
    void read() {
        cin>>m>>d>>n;
        if(!cin||m<2||m>4||d<1||d>100)throw invalid_argument("input");
        Key e{};
        for(int i=0;i<=(m>3?d:0);i++)for(int j=0;j<=(m>2?d-i:0);j++)
        for(int k=0;k<=d-i-j;k++){
           e={d-i-j-k,k,j,i}; ix.push_back(e);
        }
        if(int(ix.size())!=n)throw invalid_argument("count");
        for(int i=0;i<n;i++)pos[ix[i]]=i;
        for(int u=0;u<m;u++){
            e={};e[u]=d;ends[u]=pos.at(e);
            for(int v=u+1;v<m;v++) {
                int total=0;
                for(auto z:ix)if(!z[v]){
                    vector<int> line;
                    while(z[u]>=0) {
                        line.push_back(pos.at(z));
                        total++; z[u]--;z[v]++;
                    }
                    chains[u][v].push_back(line);
                }
                if(total!=n)throw logic_error("incomplete chains");
            }
        }
        vector<Z> b(n);vector<char> has(n);
        for(int i=0;i<n;i++){
            e={};
            for(int j=0;j<m;j++)cin>>e[j];
            int t=pos.at(e); cin>>b[t];
            if(!cin||has[t]||b[t]<-(Z(1)<<61)||b[t]>(Z(1)<<61))throw invalid_argument("coefficient");
            has[t]=1;
        }
        Vec p{};
        for(int i=0;i<m;i++)for(int j=0;j<3;j++)cin>>p[i][j];
        if(!cin)throw invalid_argument("point");
        run(p,b,0);
        cout<<m<<" vertices, degree "<<d<<", "<<leaves<<" pieces, depth "<<deep<<", smallest lower integer "<<minimum<<endl;
    }
    void run(const Vec&p,const vector<Z>&b,int depth){
        auto lo=*min_element(b.begin(),b.end());
        if (lo>0){
            minimum=min(minimum,lo);deep=max(deep,depth);
            ++leaves;return;
        }
        if(depth>100||leaves>10000000)throw runtime_error("subdivision limit");
        for(int i=0;i<m;i++)if(b[ends[i]]<=0) {
            cerr.precision(17);
            cerr<<"inconclusive at vertex "<<b[ends[i]]<<"   ";
            for(int j=0;j<3;j++)cerr<<p[i][j]<<" ";
            cerr<<"depth "<<depth<<" leaves "<<leaves<<endl;
            throw runtime_error("nonpositive vertex lower bound");
        }
        int u=0,v=1;
        double best=-1;
        for(int i=0;i<m;i++)for(int j=i+1;j<m;j++){
            double size=0;
            for(int k=0;k<3;k++){
                double x=p[i][k]-p[j][k];
                size+=x*x;
            }
            if(size>best){best=size;u=i;v=j;}
        }
        Vec a=p,c=p;
        for(int i=0;i<3;i++)a[v][i]=c[u][i]=.5*(p[u][i]+p[v][i]);
        vector<Z> left(n),right(n);
        Z z[101];
        for(auto&line:chains[u][v]){
            int k=int(line.size());
            for(int i=0;i<k;i++)z[i]=b[line[i]];
            for(int j=0;j<k;j++){
                left[line[j]]=z[0];
                right[line[k-1-j]]=z[k-1-j];
                for(int i=0;i<k-1-j;i++)z[i]=(z[i]+z[i+1])>>1;
            }
        }
        run(a,left,depth+1);
        run(c,right,depth+1);
    }
};
int main(){
    try{ Verify x;x.read(); }
    catch(const exception& e){ cerr<<e.what()<<endl;return 1;}
}
