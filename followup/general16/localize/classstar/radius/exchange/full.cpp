// Check the cube inequalities over all codes, without isometry reduction.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
using namespace std;
using U = uint32_t;
U near5[32], three[32];
long long cases[3], number[17], x[16][6];
void require(bool a) {
    if (!a)
        abort();
}
void test(int n) {
    long long t[16];
    fill(t, t + n, 1);
    for (int k = 0; k < 3; ++k) {
        long long s[6] = {}, d = 0, z = 0;
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < 6; ++j)
                s[j] += t[i] * x[i][j];
            d += t[i] * t[i];
        }
        for (auto u : s)
            z += u * u;
        if (z > 16 * d) {
            ++cases[k];
            return;
        }
        for (int i = 0; i < n; ++i) {
            long long a = 0;
            for (int j = 0; j < 6; ++j)
                a += s[j] * x[i][j];
            t[i] = max(0LL, a);
        }
    }
    abort();
}
void take(U a, int k, int n) {
    if (k == 0) {
        test(n);
        return;
    }
    while (popcount(a) >= k) {
        int i = countr_zero(a);
        a &= a - 1;
        x[n][0] = 1;
        for (int j = 0; j < 5; ++j)
            x[n][j + 1] = 1 - 2 * ((i >> j) & 1);
        take(a, k - 1, n + 1);
    }
}
void visit(U available, U freepos, int w) {
    require(w <= 16);
    ++number[w];
    for (U u = freepos; u; u &= u - 1) {
        int k = popcount(three[countr_zero(u)] & freepos);
        require(!k || k + w <= 11);
    }
    if (w >= 3)
        take(freepos, 17 - w, 0);
    while (available) {
        int i = countr_zero(available);
        available &= available - 1;
        visit(available & ~near5[i], freepos & ~near5[i], w + 1);
    }
}
int main() {
    for (int i = 0; i < 32; ++i)
        for (int j = 0; j < 32; ++j) {
            int d = popcount(U(i ^ j));
            if (d <= 1)
                near5[i] |= 1u << j;
            if (d == 3)
                three[i] |= 1u << j;
        }
    visit(~0u, ~0u, 0);
    printf("Code counts");
    for (auto u : number)
        printf(" %lld", u);
    printf("\nExcluded prefixes %lld %lld %lld\n", cases[0], cases[1], cases[2]);
    puts("PASS without symmetry reduction.");
}
