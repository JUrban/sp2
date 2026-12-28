// Check all unordered distinct pairs of nonzero sites. Input from coords.py.
// Coordinates use units of 1/sqrt(8), with a further factor 1+1/sqrt(3) on W.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <omp.h>

using vector16 = std::array<int8_t,16>;

static int dot(const vector16 &x, const vector16 &y) {
    int m=0;
    for (int i=0;i<16;++i) m+=x[i]*y[i];
    return m;
}

// Sign of a + b sqrt(3).
static int sign(int a,int b) {
    if (a<0) return -sign(-a,-b);
    if (b>=0) return a||b;
    return a*a>3*b*b?1:-1;
}

int main(int argc, char **argv) {
    const int size[4]={0,4320,65760,127200}, norm[3]={4,6,3};
    std::vector<vector16> X(size[3]);
    if (argc!=2) return 1;
    auto fp=fopen(argv[1],"rb");
    if (!fp || fread(X.data(),sizeof(vector16),X.size(),fp)!=X.size() || fgetc(fp)!=EOF) return 2;
    fclose(fp);
    for (int i=0;i<3;++i)
        for (int j=size[i];j<size[i+1];++j)
            if (dot(X[j],X[j])!=8*norm[i]) return 3;
    long long total=0;
    for (int i=0;i<3;++i) for (int j=i;j<3;++j) {
        long long hist[129]={};
#pragma omp parallel for reduction(+:hist[:129]) schedule(dynamic,32)
        for (int a=size[i];a<size[i+1];++a)
            for (int b=std::max(a+1,size[j]);b<size[j+1];++b)
                hist[64+dot(X[a],X[b])]++;
        long long pairs=0, contacts=0;
        int maximum=-65;
        for (int k=-64;k<=64;k++) if (hist[k+64]) {
            // Twelve times (squared distance minus four).
            int gap;
            if (j<2) gap=sign(12*(norm[i]+norm[j]-4)-3*k,0);
            else if (i<2) gap=sign(12*norm[i]-3*k,24-k);
            else gap=sign(4*(24-k)-48,2*(24-k));
            if (gap<0) return 4;
            if (gap==0) contacts+=hist[k+64];
            pairs+=hist[k+64];
            maximum=k;
        }
        total+=pairs;
        printf("%d %d  pairs %lld  max dot /8 %d/8  contacts %lld\n",i,j,pairs,maximum,contacts);
        fflush(stdout);
    }
    if (total!=1LL*size[3]*(size[3]-1)/2) return 5;
    printf("All %lld unordered pairs of nonzero points passed.\n",total);
}
