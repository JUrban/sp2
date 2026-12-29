// Independent check by direct signed sums. Also verifies the scalar obstruction.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <vector>

using namespace std;
using i64 = int64_t;
using wide = __int128_t;
using u = uint32_t;
using Point = pair<u,u>;
using Triple = array<i64,3>;
constexpr u all = 65535;
constexpr i64 scale = 13440;


// Inverse cyclic rotation, a shear and a translation.
u perm[3][65536];
int word[65536];

int parity(u x) { return popcount(x) & 1; }
int norm(u x, u b) { return popcount(x)+4*popcount(b); }

void init() {
    int r=0;
    for (u x=0; x<=all; ++x) {
        for (u j=0; j<16; ++j) if (x >> j & 1) {
            perm[0][x] |= 1U << ((j>>1) | ((j&1)<<3));
            perm[1][x] |= 1U << (j^((j&1)<<1));
            perm[2][x] |= 1U << (j^1);
        }
        bool ok=true;
        for (u row : {all,43690U,52428U,61680U,65280U})
            if (parity(x&row)) ok=false;
        word[x] = ok ? (r++) : -1;
    }
    assert(r==2048);
}

struct Term { u s,b; Triple z; };
vector<Term> sparse;

void prepare(const char *file, int m, int loss) {
    sparse.clear();
    map<Point,Triple> data;
    ifstream in(file);
    u s,b;
    i64 a,c,d;
    while (in>>s>>b>>a>>c>>d) {
        assert(abs(a)<4000000 && abs(c)<4000000 && abs(d)<4000000);
        assert(s<=all && b<=all && !(s&b) && word[s]>=0);
        bool put=data.emplace(Point{s,b},Triple{a,c,d}).second;
        assert(put);
    }
    assert(in.eof() && data.size()==21);
    // Dual masses of the scalar obstruction in units of 1/8645.
    constexpr int dual[][3]={
        {0,15,36995},{0,23,69432},{3,84,73728},{23,5888,188928},
        {854,1057,159744},{863,1056,110592},{4095,4096,236800},{32767,0,212992}
    };
    vector<bool> seen(1U<<27);
    i64 count=0,total=0;
    int orbits=0,bad=0;
    for (u x=0; x<=all; ++x) if (word[x]>=0) {
        for (u y=all^x; ; y=(y-1)&(all^x)) {
            if (!seen[(word[x]<<16)|y]) {
                vector<Point> q;
                auto insert=[&](u t,u z) {
                    assert(word[t]>=0 && !(t&z));
                    u i=(word[t]<<16)|z;
                    if (seen[i]) return;
                    seen[i]=true;
                    q.emplace_back(t,z);
                };
                insert(x,y);
                for (u i=0; i<q.size(); ++i)
                    for (auto& f:perm) insert(f[q[i].first],f[q[i].second]);
                ++orbits;
                count+=q.size();
                total+=i64(q.size())<<popcount(x);
                Triple mass{};
                i64 val=0;
                for (auto [t,r] : q) {
                    auto it=data.find({t,r});
                    if (it!=data.end()) {
                        assert(scale%q.size()==0);
                        for (int j=0;j<3;++j) {
                            assert(!mass[j]);
                            mass[j]=it->second[j]*(scale/i64(q.size()));
                        }
                        data.erase(it);
                    }
                    val+=8645;
                    for (auto [k,l,z]:dual)
                        if (!(k&t)) val+=(parity((k&r)|(l&t)) ? -z:z);
                }
                assert(val>=0);
                if (x==0 && y==0) assert(val==1097856);
                if (norm(x,y)>0 && norm(x,y)<8) {
                    assert(val==0);
                    ++bad;
                }
                if (mass!=Triple{}) {
                    for (auto [t,r] : q) {
                        if (t==0 && r==0) {
                            assert(mass[0]==scale*(m-loss));
                            assert(mass[2]==scale*(m/2));
                        } else if (t==0 && r==all) {
                            assert(mass[2]==scale*(m/2));
                        } else if (norm(t,r)>=8) {
                            assert(mass[0]<=0);
                            if (norm(t,all^r^t)>=8)
                                assert(mass[1]<=0 && mass[2]<=0);
                        }
                        sparse.push_back({t,r,mass});
                    }
                }
            }
            if (!y) break;
        }
    }
    assert(data.empty() && total==(1<<27) && sparse.size()==23147 && bad==3);
    cout<<"pairs, orbits, group order "<<count<<" "<<orbits<<" "<<total<<"\n";
    cout<<"scalar ceiling 1097856/8645\n";
}

void direct(int m, int kappa2) {
    i64 checks=0,zeros=0,full=0,amin=numeric_limits<i64>::max();
    wide pos=wide(1)<<100;
    vector<bool> seen(65536);
    vector<u> odd;
    for (u s=0; s<=all; ++s) if (word[s]>=0 && popcount(s)%4==2) odd.push_back(s);
    assert(odd.size()==896);
    for (u k=0; k<=all; ++k) if (!seen[k]) {
        vector<u> q{k};
        seen[k]=true;
        for (u i=0; i<q.size(); ++i) for (auto& f:perm) {
            u w=f[q[i]];
            if (!seen[w]) {
                q.push_back(w);
                seen[w]=true;
            }
        }
        vector<Term> vals;
        for (auto [s,b,z] : sparse) if (!(s&k)) {
            if (parity(b&k)) for (auto& t:z) t=-t;
            vals.push_back({s,0,z});
        }
        i64 copies=i64(q.size())<<popcount(k);
        for (u l=all^k; ; l=(l-1)&(all^k)) {
            ++checks;
            full+=copies;
            i64 a=word[k]<0 ? -scale*kappa2/2 : 0;
            if (k==0) {
                for (u s:odd) a+=parity(s&l) ? scale:-scale;
                if (all_of(sparse.begin(),sparse.end(),
                    [l](const Term& z){return !parity(z.s&l);})) {
                    // Verify triviality on the full binary code before subtracting.
                    for (u s=0;s<=all;++s) if (word[s]>=0) assert(!parity(s&l));
                    a-=128*scale*m;
                }
            }
            i64 b=a,c=a;
            for (const auto& t:vals) {
                int sign=1-2*parity(t.s&l);
                a+=sign*t.z[0];
                b+=sign*t.z[1];
                c+=sign*t.z[2];
            }
            assert(a>0);
            amin=min(amin,a);
            if (!parity(k)) {
                wide det=wide(a)*c-wide(b)*b;
                assert(det>=0);
                if (det) pos=min(pos,det);
                else {
                    assert(c==0 && b==0);
                    zeros+=copies;
                }
            }
            if (!l) break;
        }
    }
    assert(full==(1LL<<32) && zeros%32==0 && pos<numeric_limits<i64>::max());
    cout<<"direct sums, covered ambient characters "<<checks<<" "<<full<<"\n";
    cout<<"distinct zero characters "<<zeros/32<<"\n";
    cout<<"least top left, least positive determinant "<<amin<<" "<<i64(pos)<<"\n";
}

int main() {
#ifdef NDEBUG
#error Enable assertions
#endif
    init();
    cout<<"weights.txt\n";
    prepare("weights.txt",16384,4);
    direct(16384,1);
    cout<<"affine.txt\n";
    prepare("affine.txt",32768,0);
    direct(32768,32);
}
