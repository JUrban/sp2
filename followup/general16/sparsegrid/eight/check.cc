// Independent integer Fourier transform on G / 2L.
// Compile with c++ -O3 -std=c++20 check.cc -o check and run ./check
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <vector>

using Point = std::array<int, 16>; // Twice the physical coordinates.
using Basis = std::array<Point, 16>;
constexpr int n = 1 << 24;

void check(bool condition) {
    if (!condition) std::abort();
}

struct Gaussian {
    std::int64_t re = 0, im = 0;
    Gaussian operator+(Gaussian z) const { return {re + z.re, im + z.im}; }
    Gaussian operator-(Gaussian z) const { return {re - z.re, im - z.im}; }
    Gaussian times_i() const { return {-im, re}; }
};

Basis generators() {
    Basis a{};
    for (int j = 0; j < 4; ++j) {
        for (int i = 0; i < 16; ++i) a[j][i] = (i >> j) & 1;
        a[4+j][0] = a[4+j][1 << j] = 2;
    }
    a[8].fill(1);
    a[9][0] = 4;
    int m = 10;
    for (int j = 0; j < 4; ++j) {
        for (int k = j+1; k < 4; ++k) {
            for (int i = 0; i < 16; ++i)
                a[m][i] = 2 * a[j][i] * a[k][i];
            ++m;
        }
    }
    check(m == 16);
    return a;
}

// The first 8 digits encode i^(2 y.g), the last 8 encode (-1)^(y.g).
int index(const Point &y) {
    static const Basis a = generators();
    int q = 0;
    for (int j = 0; j < 16; ++j) {
        int b = 0;
        for (int i = 0; i < 16; ++i) b += y[i] * a[j][i];
        b = (b % 8 + 8) % 8;
        if (j < 8) {
            check(b % 2 == 0);
            q |= (b/2) << (2*j);
        } else {
            check(b % 4 == 0);
            q |= (b/4) << (8+j);
        }
    }
    return q;
}


void transform(std::vector<Gaussian>& f) {
    for (int r = 1; r < (1<<16); r *= 4) {
        for (int h = 0; h < n; h += 4*r) {
            for (int j = h; j < h+r; ++j) {
                Gaussian a=f[j], b=f[j+r], c=f[j+2*r], d=f[j+3*r];
                f[j]     = (a+c)+(b+d);
                f[j+r]   = (a-c)+(b-d).times_i();
                f[j+2*r] = (a+c)-(b+d);
                f[j+3*r] = (a-c)-(b-d).times_i();
            }
        }
    }
    for (int r = 1<<16; r < n; r *= 2) {
        for (int h = 0; h < n; h += 2*r) {
            for (int j = h; j < h+r; ++j) {
                Gaussian a=f[j], b=f[j+r];
                f[j]=a+b;
                f[j+r]=a-b;
            }
        }
    }
}

// Histogram with one byte per squared length. Only bins 2 through 7 are used.
std::vector<std::uint64_t> count_by_class(n);
std::array<std::uint64_t,8> total{};
void list_short(Point& x, int w, int i=0, int cost=0, int sum=0) {
    if (i==16) {
        if (sum%4 || !cost) return;
        check(cost % 4 == 0 && cost >= 8 && cost < 32);
        int k=cost/4;
        auto& m=count_by_class[index(x)];
        check(((m>>(8*k)) & 255) < 255);
        m += std::uint64_t{1}<<(8*k);
        ++total[k];
        return;
    }
    int parity=(w>>i)&1;
    for (int a=-4-parity;a<=5;a+=2) {
        if (a*a+cost>=32) continue;
        x[i]=a;
        list_short(x,w,i+1,cost+a*a,sum+a);
    }
}

std::vector<bool> visited(n,false);
std::map<std::array<int,3>,int> counts;
const Basis b=generators();
std::vector<Gaussian> spectrum(n);

void compare(Point& y, int i=0, int label=0) {
    if (i<16) {
        int base=(i<8?4:2);
        for (int k=0;k<base;++k) {
            compare(y,i+1,label+(k<<(i<8?2*i:i+8)));
            for (int j=0;j<16;++j) y[j]+=b[i][j];
        }
        for (int j=0;j<16;++j) y[j]-=base*b[i][j];
        return;
    }
    int q=index(y);
    check(!visited[q]);
    visited[q]=true;
    int a=0;
    for (int z:y) a+=z*z;
    check(a%4==0);
    int h=(a/4)%4;
    auto m=count_by_class[q];
    int rhs=(label==0?1536*256:0)-(h==1?960:h==2?1536:0);
    constexpr int coefficient[]={0,0,79872,31680,12288,4608,1536,160};
    for (int k=2;k<8;++k) {
        int num=(m>>(8*k))&255;
        if (num) check(k%4==h);
        rhs+=coefficient[k]*num;
    }
    auto z=spectrum[label];
    check(z.im==0 && 1536+3*z.re==rhs);
    check(label==0 || m || (h!=3 && rhs<=0 && (rhs!=0 || h==0)));
    check(rhs%192==0);
    counts[{int(m!=0),h,rhs/192}]++;
}

int main() {
    Point x{};
    for (unsigned a=0;a<16;++a) for (int e:{0,1}) {
        int w=0;
        for (unsigned i=0;i<16;++i) w|=(((std::popcount(i&a)+e)%2)<<i);
        list_short(x,w);
    }
    for(int k=2;k<8;++k) std::cout << "Shell " << k << " size " << total[k] << "\n";
    check(total[2]==4320 && total[3]==61440);
    for(int q=0;q<n;++q) {
        auto m=count_by_class[q];
        spectrum[q].re=16*((m>>16)&255)+((m>>24)&255);
    }
    transform(spectrum);
    Point y{};
    compare(y);
    for(bool v:visited) check(v);
    std::cout<<"Short lift, residue, eight times value, count\n";
    for(auto [r,c]:counts) std::cout<<r[0]<<" "<<r[1]<<" "<<r[2]<<" "<<c<<"\n";
    std::cout<<"All "<<n<<" entries passed\n";
}
