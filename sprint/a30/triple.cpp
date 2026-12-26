// Verify a tensor of lower integer bounds on the degree-d Bernstein coefficients
// of a positive multiple of -(b11+S).  See README.md for arithmetic assumptions.
#ifdef NDEBUG
#error Assertions must be enabled.
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <type_traits>
#include <vector>

using I128 = __int128;
using I64 = std::int64_t;
constexpr I64 unit=I64(1)<<53;
constexpr I64 grid=I64(1)<<40;
struct Axis { I64 l = 0, h = grid; };
using Box = std::array<Axis,3>;
struct Proof {
    int m, shift, accepted = 0, depth = 0, splits = 0, wide = 0;
    I64 cap;

    // Degree d Bernstein coefficients of x and x^2 on a subinterval.
    // These have absolute errors bounded by 2/grid and 3/grid respectively.
    void powers(Axis axis, I64 *x, I64 *xx) const {
        int d = m-1;
        I128 l = I128(cap+unit)*axis.l/unit-grid;
        I128 h = I128(cap+unit)*axis.h/unit-grid;
        for(int i=0;i<m;++i){
            x[i] = I64(((d-i)*l+i*h)/d);
            xx[i] = I64(((d-i)*(d-i-1)*l*l+2*i*(d-i)*l*h+i*(i-1)*h*h)/(grid*d*(d-1)));
        }
    }

    // Seek a nonnegative multiplier of the three-vector Gram determinant.
    // Lower bound L and upper bound H are fractions; H starts at infinity.
    template<typename Int>
    bool determinant(Box box, int axis, const Int *a, Int minimum) const {
        I64 x[3][41], xx[3][41];
        for(int j=0;j<3;++j) powers(box[(axis+j)%3],x[j],xx[j]);
        const I64 limit=I64(1)<<62;
        int down=0;
        while((minimum>>down)<-limit) ++down;
        I64 L=0, ld=1, H=1, hd=0;
        const I128 den=I128(grid)*grid;
        for(int i=0;i<m;++i) for(int j=0;j<m;++j) {
            I64 c = grid-xx[0][i]-xx[1][j]+21;
            I128 t = I128(2)*x[0][i]*x[1][j];
            for(int k=0;k<m;++k){
                // Upper bound on the determinant coefficient times grid.
                I64 D = c-xx[2][k]+I64((t*x[2][k]+den-1)>>80);
                // Lower bound after downward rescaling, capping only positive entries.
                I64 z = I64(std::min(Int(limit),a[(i*m+j)*m+k]>>down));
                if(z<=0) {
                    if(D>=0) return false;
                    if(I128(-z)*ld>I128(L)*(-D)){L=-z;ld=-D;}
                } else if(D>0) {
                    if(I128(z)*hd<I128(H)*D){H=z;hd=D;}
                }
                if(I128(L)*hd>=I128(H)*ld) return false;
            }
        }
        return true;
    }

    template<typename Int>
    void prove(Box box, int dep, Int *a) {
        assert(dep<=112);
        depth=std::max(dep,depth);
        if(box[0].l>box[1].h || box[0].l>box[2].h || box[1].l>box[2].h) return;
        int n=m*m*m;
        const Int minimum=*std::min_element(a,a+n);
        if(minimum>=0) {++accepted;return;}
        if constexpr(std::is_same_v<Int,I128>) {
            // Narrow only when the scaled entries can be averaged without overflow.
            const I128 limit=I128(1)<<(62+shift);
            if(std::all_of(a,a+n,[limit](I128 x){return x>=-limit && x<limit;})){
                std::vector<I64> small(n);
                for(int i=0;i<n;++i)small[i]=I64(a[i]>>shift);
                prove(box,dep,small.data());
                return;
            }
        }
        int axis=dep%3;
        if(determinant(box,axis,a,minimum)){++accepted;return;}
        ++splits;
        if constexpr(std::is_same_v<Int,I128>) ++wide;
        assert(splits<1000000 && dep<112);
        static std::array<std::vector<Int>,112> l,r;
        auto& left=l[dep];
        auto& right=r[dep];
        left.resize(n);
        right.resize(n);
        // de Casteljau applied to m^2 independent lines. Rotate axes at output.
        for(int start=0;start<m*m;start+=128) {
            int w=std::min(128,m*m-start);
            for(int len=m;len>0;--len){
                for(int j=start;j<start+w;++j){
                    left[j*m+m-len]=a[j];
                    right[j*m+len-1]=a[(len-1)*m*m+j];
                }
                for(int i=0;i<len-1;++i){
                    Int *p=a+i*m*m+start;
                    for(int j=0;j<w;++j) p[j]=(p[j]+p[j+m*m])>>1;
                }
            }
        }
        assert((box[axis].l+box[axis].h)%2==0);
        I64 mid=(box[axis].l+box[axis].h)/2;
        Box inner=box;
        inner[axis].h=mid;
        box[axis].l=mid;
        prove(inner,dep+1,left.data());
        prove(box,dep+1,right.data());
    }
};

int main(int argc,char **argv){
    static_assert(std::endian::native==std::endian::little && (-3>>1)==-2);
    assert(argc==4);
    Proof p;
    p.m=std::atoi(argv[1])+1;
    p.cap=std::strtoll(argv[2],nullptr,10);
    p.shift=std::atoi(argv[3]);
    assert(p.m>=3 && p.m<=41 && p.cap>0 && p.cap<unit && p.shift>=0 && p.shift<64);
    std::vector<I128> input(p.m*p.m*p.m);
    auto count=fread(input.data(),sizeof(I128),input.size(),stdin);
    assert(count==input.size());
    const I128 limit=I128(1)<<126;
    for(auto x:input) assert(x>=-limit && x<limit);
    p.prove(Box{},0,input.data());
    assert(p.accepted>0);
    printf("accepted=%d splits=%d wide=%d depth=%d\n",p.accepted,p.splits,p.wide,p.depth);
}
