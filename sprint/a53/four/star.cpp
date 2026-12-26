// Simultaneous bounds on a distinguished star and its complementary K4.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#ifdef NDEBUG
#error Enable assertions
#endif

using namespace std;
using ll = long long;
constexpr int W[21]={0,25,100,225,400,625,900,1225,1600,2025,2500,3035,3650,4325,5050,6050,7400,8300,8950,9500,10000};
constexpr int S = 1<<18;
constexpr ll M = 10000LL*S;
using Vertex = array<int,5>;
using Simplex = array<Vertex,5>;
using Mask = array<uint16_t,7>;
using Masks = array<Mask,5>;

bool bit(int bits, int i) { return (bits >> i) & 1; }

Mask test(const Vertex &x) {
    ll q[5][5] = {}, L = 6*M, k4 = 0;
    for (int i=0; i<5; ++i) for (int j=i+1; j<5; ++j) {
        int z = abs(x[i]-x[j]);
        z = min(z,40*S-z);
        assert(0<=z && z<=20*S);
        int k = z/S, m = z%S;
        ll cost = ll(W[k])*(S-m)+ll(W[min(k+1,20)])*m;
        q[i][j] = cost;
        L -= cost;
        if (i) k4 += cost;
    }
    assert(L>=0);
    Mask masks{};
    // Enumerate all nontrivial cuts, fixing bit 4 to zero.
    for (int c=1; c<16; ++c) {
        int n = __builtin_popcount(c);
        int k = n-bit(c,0);
        if ((n==2 || n==3) && k4>k*(4-k)*M) continue;
        ll within = 0, cross = 0;
        for (int i=0; i<5; ++i) for (int j=i+1; j<5; ++j) {
            if (bit(c,i)!=bit(c,j)) continue;
            if (i) within=max(within,q[i][j]);
            else cross=max(cross,q[i][j]);
        }
        ll e=max(within,cross);
        if (1000*e<=205*L) masks[0]|=1<<c;
        if (1000*e<=300*L && 100*L>=75*M) masks[1]|=1<<c;
        if (1000*cross<=400*M && 1000*within<=730*M && 100*L>=125*M) masks[2]|=1<<c;
        if (1000*cross<=526*M && 1000*within<=857*M && 100*L>=143*M) masks[3]|=1<<c;
        if (1000*cross<=540*M && 1000*within<=880*M && 100*L>=153*M) masks[4]|=1<<c;
        if (10000*cross<=5100*M && 1000*within<=843*M && 1000*L>=1370*M) masks[5]|=1<<c;
        if (10000*cross<=4325*M && 1000*within<=760*M && 1000*L>=1335*M) masks[6]|=1<<c;
    }
    return masks;
}

constexpr int DEPTH=30;
ll counts[DEPTH+1];
void prove(const Simplex &x, const Masks &m, int depth=0) {
    ++counts[depth];
    for (int i=0; i<7; ++i)
        if (m[0][i]&m[1][i]&m[2][i]&m[3][i]&m[4][i]) return;
    assert(depth<DEPTH);
    // Bisect on a longest edge. Both new simplices must be accepted.
    int a=0,b=0;
    ll maxd=0;
    for (int i=0; i<5; ++i) for (int j=0; j<i; ++j) {
        ll d=0;
        for (int k=0; k<5; ++k)
            d += ll(x[i][k]-x[j][k])*(x[i][k]-x[j][k]);
        if (d>maxd) { a=i; b=j; maxd=d; }
    }
    assert(maxd>0);
    Vertex p;
    for (int k=0; k<5; ++k) {
        int u=x[a][k]+x[b][k];
        assert(u%2==0);
        p[k]=u/2;
    }
    auto pm=test(p);
    for (int e:{a,b}) {
        auto y=x;
        auto w=m;
        y[e]=p;
        w[e]=pm;
        prove(y,w,depth+1);
    }
}

int main() {
    // Vertex 0 is the star center. The other four phases are sorted.
    static Mask cache[41][41][41][41];
    for (int a=0;a<=40;a++) for (int b=a;b<=40;b++)
    for (int c=b;c<=40;c++) for (int d=c;d<=40;d++)
        cache[a][b][c][d]=test({0,a*S,b*S,c*S,d*S});
    for (int a=0;a<40;a++) for (int b=a;b<40;b++)
    for (int c=b;c<40;c++) for (int d=c;d<40;d++) {
        Vertex perm={0,1,2,3,4};
        do {
            Vertex v={0,a,b,c,d};
            Simplex x;
            Masks masks;
            bool ok=true;
            for (int i=0; i<5; ++i) {
                if (i) ++v[perm[i]];
                if (i && perm[i]<4 && v[perm[i]]>v[perm[i]+1]) {
                    ok=false;
                    break;
                }
                masks[i]=cache[v[1]][v[2]][v[3]][v[4]];
                x[i]=v;
                for (auto &u:x[i]) u*=S;
            }
            if (ok) prove(x,masks);
        } while (next_permutation(perm.begin()+1,perm.end()));
    }
    assert(counts[0]==40LL*40*40*40);
    for (int i=0;i<=DEPTH;i++) if (counts[i])
        printf("depth %d: %lld simplices\n",i,counts[i]);
    puts("Star cuts passed");
}
