// Integer-only dyadic subdivision for the physical and Fourier rays.
// Compile with g++ -std=c++17 -O3 dyadic.cpp -lgmpxx -lgmp
#ifdef NDEBUG
#error Enable assertions
#endif
#include <gmpxx.h>
#include <cassert>
#include <cstdlib>
#include <vector>
#include <iostream>
#include <algorithm>
using Z = mpz_class;
using Poly = std::vector<Z>;

// Replace a(X) by a(1+X). Nested multiplication uses additions only.
void translate(Poly &a){
    int d=int(a.size())-1;
    for(int k=d-1;k>=0;k--)
        for(int j=k;j<d;j++) a[j]+=a[j+1];
}

// Input a lower polynomial on [0,1], output a bound at all points of that interval.
bool done(const Poly& a){
    if (a[0]<=0) return false;
    Z v=a[0];
    for(size_t j=1;j<a.size();j++) if(a[j]<0){
        v+=a[j];
        if(v<=0) return false;
    }
    return true;
}

unsigned bits(const Z &a){ return mpz_sizeinbase(a.get_mpz_t(),2); }

// Lower all coefficients by rounding down after a common division.
// Round the two children independently after exact translation and scaling.
void divide(Poly &a, unsigned shift){
    for(auto &x : a)
        mpz_fdiv_q_2exp(x.get_mpz_t(),x.get_mpz_t(),shift);
}

// Use only on [0,1] after translation to each child's own coordinates.
void prune(Poly &a){
    while(a.size()>1 && a.back()>=-1 && a.back()<=1){
        if(a.back()<0) a[0]-=1;
        a.pop_back();
    }
}

struct Proof {
    static constexpr int maxdepth=140;
    unsigned prec;
    Z start=0, mode=0;
    int leaves=0,nodes=0,depth=0;

    // The test only needs to cover parameter s >= start, at scale 2^maxdepth.
    void check(Poly &a, const Z &left, const Z &width, int dep, int budget){
        assert(++nodes<5000000);
        if(left+width<start) return;
        depth=std::max(depth,dep);
        if(done(a)){ ++leaves; return; }
        if(dep==maxdepth || a.size()==1 || (a[0]<=0 && left>=start)){
            std::cerr << "unresolved depth " << dep << " left " << left
                      << " start " << start << " degree " << a.size()-1
                      << " constant bits " << bits(a[0]) << "\n";
            std::exit(2);
        }
        // Keep extra precision for the initial decreasing part of the ray.
        int shift=std::max(0,int(bits(a[0]))-int(prec));
        if(left<mode) shift=std::min(shift,std::max(0,budget));
        divide(a,shift);
        prune(a);
        Poly b=a;
        int d=int(a.size())-1;
        for(int j=0;j<=d;++j){
            b[j]<<=(d-j);
            mpz_fdiv_q_2exp(a[j].get_mpz_t(),a[j].get_mpz_t(),j);
        }
        translate(b);
        divide(b,d);
        prune(a); prune(b);
        Z half=width>>1;
        assert(half>0 && half+half==width);
        check(a,left,half,dep+1,budget-shift);
        check(b,left+half,half,dep+1,budget-shift);
    }

    void run(Poly &a, int n, const Z &numer, const Z &denom, int logL, const Z &h0){
        Z L=Z(1)<<logL;
        assert(numer>=0 && denom>0 && numer<denom*L);
        start=(numer<<maxdepth)/denom;
        mode=Z(n)<<maxdepth;
        // Exact Taylor test for the unbounded tail, independent of the subdivision.
        Poly tail=a;
        translate(tail);
        assert(std::all_of(tail.begin(),tail.end(),[](const Z &v){return v>0;}));
        check(a,Z(0),L<<maxdepth,0,int(bits(h0))-int(prec));
        assert(leaves>0);
        std::cout << leaves << " " << depth << " ";
    }
};

int main(){
    int n,d;
    unsigned precision;
    Z numer,denom;
    std::cin >> n >> d >> precision >> numer >> denom;
    assert(std::cin && n>0 && n<=100000 && d>=1 && d<=4095 && d%2==1);
    assert(numer>0 && denom>0 && precision>=64 && precision<=16384);
    Poly p(d+1),h(d+1);
    Z p0=0,h0=0;
    for(int j=0;j<=d;j++){
        std::cin >> p[j];
        assert(std::cin && bits(p[j])<=65536);
        h[j]=j%2 ? -p[j] : p[j];
        p0+=p[j]; h0+=h[j];
    }
    assert(p[d]>0 && p0>0 && h0>0);
    translate(p); translate(h);
    int logL=0;
    while ((1<<logL)<6*d+2*n) ++logL;
    // At degree k scale by (2L)^k times the product of (n+2i), k<=i<d.
    Z scale=1;
    for(int k=d;k>=0;--k){
        Z t=scale<<(k*(logL+1));
        p[k]*=t;
        h[k]*=t;
        if(k%2) h[k]=-h[k];
        else p[k]=-p[k];
        if(k) scale*=n+2*(k-1);
    }
    assert(-p[0]==p0*scale && h[0]==h0*scale);
    Proof fourier{precision}, physical{precision};
    fourier.run(h,n,0,1,logL,h[0]);
    physical.run(p,n,numer,denom,logL,h0*scale);
    std::cout << logL << " " << p0 << " " << h0 << "\n";
}
