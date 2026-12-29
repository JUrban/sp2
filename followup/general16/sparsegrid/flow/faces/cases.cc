// Cover all pairs of strictly negative inner product in the two
// exceptional orientations. A single argument restricts to that job.
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <set>
#include <vector>

using namespace std;
using Action = array<int,16>;
using Row = array<unsigned,2>;  // support, negative entries
using Pair = array<unsigned,3>; // supports and common positions with opposite signs
constexpr int limit = 512;
using Array = bitset<limit>;

void check(bool ok) {
    if (!ok) {
        cerr << "case check failed\n";
        exit(1);
    }
}
unsigned parity(unsigned x) { return popcount(x) & 1; }

int product(Row x, Row y) {
    unsigned common = x[0] & y[0];
    return popcount(common)-2*popcount(common & (x[1]^y[1]));
}

unsigned image(unsigned a, const Action& g) {
    unsigned result = 0;
    for (; a; a &= a-1) result |= 1U << g[countr_zero(a)];
    return result;
}

vector<Action> stabilizer(const vector<unsigned>& supports) {
    set<unsigned> S(supports.begin(),supports.end());
    vector<Action> group;
    // Try all affine permutations of the pairs and all affine flips.
    for (int a=1; a<8; ++a) for (int b=1; b<8; ++b) if (a!=b)
    for (int c=1; c<8; ++c) if (c!=a && c!=b && c!=(a^b))
    for (int t=0; t<8; ++t) for (int h=0; h<16; ++h) {
        Action g;
        for (int j=0; j<16; ++j) {
            int k=t;
            if (j&2) k^=a;
            if (j&4) k^=b;
            if (j&8) k^=c;
            g[j]=2*k+((j&1)^parity(h&(8+(j>>1))));
        }
        bool ok=true;
        for (unsigned s : supports) if (!S.count(image(s,g))) {
            ok=false;
            break;
        }
        if (ok) group.push_back(g);
    }
    check(group.size()==384);
    return group;
}

Array adj[limit];
uint64_t nodes;

// Compute greedy colors on the candidate vertices. Each initial
// segment uses at most the color at its last vertex.
bool clique(Array candidates, int k) {
    ++nodes;
    if (k==0) return true;
    if (int(candidates.count())<k) return false;
    int order[limit],bound[limit],n=0,c=0;
    for (Array left=candidates; left.any();) {
        ++c;
        Array next=left;
        while (next.any()) {
            int i=next._Find_first();
            left.reset(i);
            next.reset(i);
            next &= ~adj[i];
            order[n]=i;
            bound[n++]=c;
        }
    }
    while (n>0) {
        --n;
        if (bound[n]<k) return false;
        int i=order[n];
        candidates.reset(i);
        if (clique(candidates & adj[i],k-1)) return true;
    }
    return false;
}

int job=0, select_job=-1;
void test(int orientation, const vector<Row>& all, Pair pair) {
    Row x{pair[0],0},y{pair[1],pair[2]};
    int low=product(x,y);
    check(low<0);
    int id=job++;
    if (select_job>=0 && id!=select_job) return;
    auto ok=[&](Row u, Row v) { int d=product(u,v);return low<=d && d<=0; };
    vector<Row> common;
    for (auto v:all) if (ok(x,v)&&ok(y,v)) common.push_back(v);
    int m=common.size();
    check(m<=limit);
    Array candidates;
    for (int i=0;i<m;++i) {
        candidates.set(i);
        adj[i].reset();
        for (int j=0;j<m;++j) if (ok(common[i],common[j])) adj[i].set(j);
    }
    nodes=0;
    check(!clique(candidates,15));
    cout<<id<<" "<<orientation<<" "<<pair[0]<<" "<<pair[1]<<" "<<pair[2]
        <<" "<<low<<" "<<m<<" "<<nodes<<endl;
}

void cases(int choice) {
    vector<unsigned> supports;
    vector<Row> all;
    for (int a=1;a<8;++a) {
        vector<int> p;
        for (int i=0;i<8;++i)
            if (int(parity(i&a))==(choice^(a==1))) p.push_back(i);
        check(p.size()==4);
        for (int t=0;t<16;++t) if (parity(t)) {
            unsigned mask=0;
            for (int k=0;k<4;++k) mask |= 1U << (2*p[k]+((t>>k)&1));
            supports.push_back(mask);
            for (unsigned b=mask;;b=(b-1)&mask) {
                all.push_back({mask,b});
                if (!b) break;
            }
        }
    }
    check(supports.size()==56 && all.size()==896);
    auto group=stabilizer(supports);
    set<Pair> seen;
    for (unsigned a:supports) for (unsigned b:supports) {
        unsigned mask=a&b;
        for (unsigned m=mask;m;m=(m-1)&mask) {
            if (2*popcount(m)<=popcount(mask) || seen.count(Pair{a,b,m})) continue;
            for (auto& g:group) {
                auto i=image(a,g),j=image(b,g),k=image(m,g);
                seen.insert({i,j,k});
                seen.insert({j,i,k});
            }
            test(choice,all,{a,b,m});
        }
    }
}
int main(int argc,char** argv) {
    if (argc>1) select_job=atoi(argv[1]);
    cases(0);
    cases(1);
    if (select_job>=0) check(select_job<job);
    else cout<<"total "<<job<<endl;
}
