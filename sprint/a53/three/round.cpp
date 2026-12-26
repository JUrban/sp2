// Simultaneous cut rounding for 3+2. Read pair.md for the test specification.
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
constexpr int knots[3][21] = {
    {0,25,100,225,400,625,900,1225,1600,2025,2500,3035,3650,4325,5050,6050,7400,8300,8950,9500,10000},
    {0,25,100,225,400,625,900,1225,1600,2025,2500,3035,3650,4325,5050,5890,7000,8250,8900,9500,10000},
    {0,25,100,225,400,625,900,1225,1600,2025,2500,3035,3650,4325,5050,5890,6500,8250,8900,9500,10000}
};
constexpr int S = 1<<18;
constexpr ll M = 10000LL*S;
using Vertex = array<int,5>;
using Simplex = array<Vertex,5>;
using Mask = array<uint16_t,5>;
using Masks = array<Mask,5>;

bool bit(int bits, int i) { return (bits >> i) & 1; }

Mask test(const Vertex &x, int A, int profile) {
    auto &W = knots[profile];
    ll q[5][5] = {}, L = 6*M, stars[5] = {}, QA = 0;
    ll loss_w = 600000000;
    int max_residue = 0;
    for (int i=0; i<5; ++i) for (int j=i+1; j<5; ++j) {
        int z = abs(x[i]-x[j]);
        z = min(z,40*S-z);
        assert(0<=z && z<=20*S);
        int k = z/S, m = z%S;
        max_residue = max(max_residue,min({z,20*S-z,4*S}));
        ll cost = ll(W[k])*(S-m)+ll(W[min(k+1,20)])*m;
        q[i][j] = cost;
        L -= cost;
        stars[i] += cost;
        stars[j] += cost;
        if (bit(A,i) && bit(A,j)) QA += cost;
        if (profile==0) {
            // Round 10^8 w(t) upward at t=z/(20 S).
            ll den = ll(20*S)*(16LL*(20*S)+36LL*z);
            loss_w -= ll((__int128(100000000)*52*z*z+den-1)/den);
        }
    }
    assert(L>=0);
    // Profile 1 loss dominates .7 p on every edge via the linear majorant.
    if (profile==1) assert(2600*L >= 2380000LL*max_residue);
    Mask masks{};
    if (profile==0 && loss_w>=67058824) masks[1]=1; // exception
    // Enumerate all nontrivial cuts, fixing bit 4 to zero.
    for (int c=1; c<16; ++c) {
        int n = __builtin_popcount(c);
        bool balanced = (n==2 || n==3);
        ll within = 0, cross = 0, excess_A = QA;
        bool bad = false;
        for (int i=0; i<5; ++i) {
            // Cost on the complete graph after dropping vertex i.
            int cut4 = (n-bit(c,i))*(4-n+bit(c,i));
            if (balanced && 6*M-L-stars[i] > cut4*M) {
                bad=true;
                break;
            }
            for (int j=i+1; j<5; ++j) {
                if (bit(c,i)!=bit(c,j)) {
                    if (bit(A,i) && bit(A,j)) excess_A -= M;
                } else if (bit(A,i)==bit(A,j)) {
                    within=max(within,q[i][j]);
                } else {
                    cross=max(cross,q[i][j]);
                }
            }
        }
        if (bad) continue;
        if (!balanced) excess_A=0; // the A condition concerns balanced cuts
        ll e=max(within,cross);
        if (profile==0) {
            if (100*excess_A<=85*L && 1000*e<=332*L) masks[0]|=1<<c;
        } else {
            if (100*excess_A<=85*L) {
                if (100*e<=17*L) masks[0]|=1<<c;
                if (100*e<=19*L && 1000*L>=705*M) masks[1]|=1<<c;
                if (1000*e<=332*L && 1000*L>=845*M) masks[2]|=1<<c;
            }
            if (10*excess_A<=14*M) {
                if (1000*e<=614*M && 100*L>=149*M) masks[3]|=1<<c;
                if (100*L>=163*M) {
                    if (profile==1) masks[4]=1; // second exception
                    if (profile==2 && 1000*e<=656*M) masks[4]|=1<<c;
                }
            }
        }
    }
    return masks;
}

constexpr int DEPTH=30;
ll counts[DEPTH+1];
void prove(const Simplex &x, const Masks &m, int A, int profile, int depth=0) {
    ++counts[depth];
    for (int i=0; i<5; ++i)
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
    auto pm=test(p,A,profile);
    for (int e:{a,b}) {
        auto y=x;
        auto w=m;
        y[e]=p;
        w[e]=pm;
        prove(y,w,A,profile,depth+1);
    }
}

int main() {
    for (int profile: {0,1,2}) {
        fill_n(counts,DEPTH+1,0LL);
        // Two cyclic classes, according as the two B entries are adjacent or not.
        for (int A: {7,11}) {
            static Mask cache[41][41][41][41];
            for (int a=0;a<=40;a++) for (int b=a;b<=40;b++)
            for (int c=b;c<=40;c++) for (int d=c;d<=40;d++)
                cache[a][b][c][d]=test({0,a*S,b*S,c*S,d*S},A,profile);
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
                    if (ok) prove(x,masks,A,profile);
                } while (next_permutation(perm.begin()+1,perm.end()));
            }
        }
        assert(counts[0]==2LL*40*40*40*40);
        for (int i=0;i<=DEPTH;i++) if (counts[i])
            printf("profile %d depth %d: %lld simplices\n",profile,i,counts[i]);
    }
    puts("All three cut checks passed");
}
