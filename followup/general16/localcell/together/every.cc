// Independent check at squared length ten. Use the other frame in the paper.
// Every coordinate, including that of a dual vector, is doubled.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <set>
#include <vector>
#include <omp.h>

using row = std::array<int,16>;
using points = std::vector<row>;
using wide = __int128;

void require(bool b) {
    if (!b) std::abort();
}

int dot(const row &x, const row &y) {
    int t=0;
    for (int i=0;i<16;++i) t+=x[i]*y[i];
    return t;
}

row difference(row x, const row &y) {
    for (int i=0;i<16;++i) x[i]-=y[i];
    return x;
}

void generate(points &A, row &v, int pos, int mask, int need, bool dual) {
    if (need<__builtin_popcount(static_cast<unsigned>(mask))) return;
    if (pos==16) {
        if (need) return;
        int n=0,s=0,w=0;
        for (int i=0;i<16;++i) {
            n+=v[i];
            if ((v[i]+4)%4>=2) {
                s^=i;
                w++;
            }
        }
        if (dual ? n%4==0 : (w%2==0 && s==0)) A.push_back(v);
        return;
    }
    for (int x=-4+(mask&1);x<=4;x+=2) if (x*x<=need) {
        v[pos]=x;
        generate(A,v,pos+1,mask>>1,need-x*x,dual);
    }
}

points lattice(int need) {
    row v;
    points A;
    for (int mask: {0,65535}) generate(A,v,0,mask,need,false);
    return A;
}

// Signed determinant of a selected minor by fraction-free elimination.
// All stored entries are minors, bounded by 24^8, with products in 128 bits.
wide minor(const points &A, std::mt19937 &rng) {
    wide R[16][16];
    int ids[16];
    for (int i=0;i<16;++i) {
        int j;
        do {
            j=static_cast<int>(rng()%A.size());
        } while (std::find(ids,ids+i,j)!=ids+i);
        ids[i]=j;
        for (int k=0;k<16;++k) R[i][k]=A[j][k];
    }
    wide last=1;
    int sign=1;
    for (int i=0;i<15;++i) {
        int k=i;
        while (k<16 && R[k][i]==0) k++;
        if (k==16) return 0;
        if (k!=i) {
            std::swap(R[k],R[i]);
            sign=-sign;
        }
        for (int j=i+1;j<16;++j) for (int l=i+1;l<16;++l) {
            wide n=R[j][l]*R[i][i]-R[j][i]*R[i][l];
            require(n%last==0);
            R[j][l]=n/last;
        }
        last=R[i][i];
    }
    return sign*R[15][15];
}

int main() {
    points S=lattice(16),T=lattice(24),B;
    row v,t={};
    for (int i:{1,2,3,4,8,12}) t[i]=2;
    require(S.size()==4320 && T.size()==61440 && std::count(T.begin(),T.end(),t)==1);
    points U;
    for (auto s:S) if (dot(t,s)==12) U.push_back(s);
    require(U.size()==72);

    for (int a=0;a<16;++a) for (int c:{0,1}) {
        int mask=0;
        for (int i=0;i<16;++i) if (__builtin_parity(a&i)==c) mask|=1<<i;
        generate(B,v,0,mask,16,true);
    }
    require(B.size()==522720 && std::set<row>(B.begin(),B.end()).size()==B.size());

    int perp=0;
    points D;
    for (const auto &b:B) {
        require(dot(b,b)==16);
        if (dot(b,t)) continue;
        ++perp;
        bool ok=true;
        for (const auto &s:U) if (std::abs(dot(s,b))>4) {
            ok=false;
            break;
        }
        if (ok) {
            row d;
            for (int i=0;i<16;++i) d[i]=t[i]+b[i];
            require(dot(d,d)==40);
            D.push_back(d);
        }
    }
    std::printf("Other frame. Perpendicular %d. Candidates %zu.\n",perp,D.size());
    require(perp==161910 && D.size()==7560);
    int matched=0, maximum=0;
    S.insert(S.end(),T.begin(),T.end());
    #pragma omp parallel for reduction(+:matched) reduction(max:maximum) schedule(dynamic,32)
    for (int j=0;j<static_cast<int>(D.size());++j) {
        points neighbors;
        for (const auto &x:S) {
            auto a=difference(x,D[j]);
            int n=dot(a,a);
            if (n==16 || n==24) neighbors.push_back(a);
        }
        require(neighbors.size()==410);
        std::mt19937 rng(16+j);
        for (int attempt=1;attempt<=4096;++attempt) {
            wide m=minor(neighbors,rng);
            if ((m<0?-m:m)==8*65536) {
                maximum=std::max(maximum,attempt);
                matched++;
                break;
            }
        }
    }
    require(matched==7560);
    std::printf("Each had 410 shared sites. Determinants of absolute value 8 for all %d.\n",matched);
    std::printf("Most trials needed %d.\n",maximum);
}
