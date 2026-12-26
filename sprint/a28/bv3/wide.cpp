// Integer upper Bernstein arrays for L and the Gram determinant on the same cube.
// Compile with a C++20 compiler supporting __int128 and assertions enabled.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif

using Z = __int128;
using Tensor = std::vector<Z>;
using Point = std::array<std::uint64_t,3>;
static int n, size3, deepest = 0;
static std::uint64_t outside, nonpositive, infeasible, multiplier;

// Exact comparison of a/b and c/d by quotient and remainder. Inverting positive
// residual fractions reverses the order. The divisors strictly decrease.
static bool greater(Z a, Z b, Z c, Z d) {
    assert(a>=0 && b>0 && c>=0 && d>0);
    for (;;) {
        Z x=a/b, y=c/d;
        if (x!=y) return x>y;
        Z r=a%b, s=c%d;
        if (r==0 || s==0) return r>s;
        Z old_b=b;
        a=d; b=s; c=old_b; d=r;
    }
}

// Elevate only the 27 determinant coefficients when a multiplier is needed.
// Each pass omits the common positive denominator D*(D-1).
static Tensor elevate(Tensor a) {
    const int d=n-1;
    for (int pass=0;pass<3;pass++) {
        const int rows=a.size()/3;
        Tensor b(rows*n);
        for (int i=0;i<rows;i++) for (int j=0;j<n;j++)
            b[i*n+j]=a[i]*(d-j)*(d-j-1)+a[i+rows]*2*j*(d-j)+a[i+2*rows]*j*(j-1);
        a.swap(b);
    }
    return a;
}

static bool done(const Tensor& A, const Tensor& gram) {
    const Z *f=A.data();
    if (*std::max_element(f,f+size3)<=0) {nonpositive++; return true;}
    if (*std::max_element(gram.begin(),gram.end())<0) {infeasible++; return true;}
    if (*std::min_element(gram.begin(),gram.end())>=0) return false;
    auto g=elevate(gram);
    Z a=0, b=1;
    for (int i=0;i<size3;i++) if (f[i]>0) {
        if (g[i]>=0) return false;
        if (greater(f[i],-g[i],a,b)) {a=f[i]; b=-g[i];}
    }
    for (int i=0;i<size3;i++) if (g[i]>0) {
        if (greater(a,b,-f[i],g[i])) return false;
    }
    multiplier++;
    return true;
}

static void split(const Tensor& A, Tensor& left, Tensor& right, int n,int axis) {
    int step=(axis==0?n*n:axis==1?n:1);
    for (int start=0; start<n*n*n; start+=n*step) {
        for (int p=start; p<start+step; p++) {
            Z line[32];
            for (int i=0;i<n;i++) line[i]=A[p+i*step];
            for (int i=0;i<n;i++) {
                left[p+i*step]=line[0];
                right[p+(n-1-i)*step]=line[n-1-i];
                // C++20 signed right shift rounds toward minus infinity.
                for (int j=0;j<n-1-i;j++) line[j]=(line[j]+line[j+1]+1)>>1;
            }
        }
    }
}

static void cover(const Tensor& A, const Tensor& gram, Point lo, Point hi, int depth) {
    deepest=std::max(deepest,depth);
    if (lo[0]>hi[1] || lo[0]>hi[2] || lo[1]>hi[2]) {outside++; return;}
    if (done(A,gram)) return;
    if (depth>=180) {
        std::cerr << "unresolved box at " << lo[0] << " " << lo[1] << " " << lo[2] << "\n";
        std::exit(2);
    }
    int axis=depth%3;
    Point a=lo,b=hi;
    a[axis]=b[axis]=(lo[axis]+hi[axis])/2;
    assert(lo[axis]<a[axis] && b[axis]<hi[axis]);
    static Tensor store[180][2];
    Tensor &L=store[depth][0], &R=store[depth][1];
    L.resize(A.size()); R.resize(A.size());
    split(A,L,R,n,axis);
    Tensor gL(27),gR(27);
    split(gram,gL,gR,3,axis);
    cover(L,gL,lo,b,depth+1);
    cover(R,gR,a,hi,depth+1);
}

int main() {
    std::cin >> n;
    assert(n>=3 && n<=32);
    size3=n*n*n;
    Tensor A(size3),gram(27);
    auto read=[](Tensor& data,Z lim) {
      for (Z &v:data) {
        std::string s;
        std::cin >> s;
        assert(!s.empty());
        const int offset=s[0]=='-';
        assert((int)s.size()>offset);
        for (int i=offset;i<(int)s.size();i++) {
            int k=s[i]-'0';
            assert(k>=0 && k<=9 && v<=(lim-k)/10);
            v=10*v+k;
        }
        if (offset) v=-v;
      }
    };
    read(A,Z(1)<<124);
    read(gram,Z(1)<<88);
    std::string more;
    assert(!(std::cin>>more));
    auto h=std::uint64_t(1)<<60;
    cover(A,gram,{0,0,0},{h,h,h},0);
    std::cout << "PASS " << nonpositive << " " << infeasible << " " << multiplier
              << " " << outside << " " << deepest << "\n";
}
