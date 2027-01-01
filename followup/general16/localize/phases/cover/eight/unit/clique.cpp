#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
using namespace std;
using B = __uint128_t;
inline int lo(B x) {
    return uint64_t(x) ? countr_zero(uint64_t(x)) : 64 + countr_zero(uint64_t(x >> 64));
}
inline int sizeb(B x) { return popcount(uint64_t(x)) + popcount(uint64_t(x >> 64)); }
struct Test {
    B a[128];
    int64_t calls = 0, limit;
    bool find(B s, int k) {
        if (++calls > limit)
            return true;
        if (sizeb(s) < k)
            return false;
        if (k <= 1)
            return true;
        B rest = s;
        for (int i = 1; i < k; i++) {
            B t = rest;
            while (t) {
                int j = lo(t);
                rest ^= B(1) << j;
                t &= ~a[j] & rest;
            }
            if (!rest)
                return false;
        }
        while (rest) {
            int j = lo(rest);
            rest ^= B(1) << j;
            s ^= B(1) << j;
            if (find(s & a[j], k - 1))
                return true;
        }
        return false;
    }
};
extern "C" int64_t solve(int n, const unsigned char *m, int64_t limit) {
    Test t{};
    t.limit = limit;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            if (m[i * n + j])
                t.a[i] |= B(1) << j;
    bool ok = t.find(n == 128 ? ~B(0) : (B(1) << n) - 1, 17);
    return ok ? -t.calls : t.calls;
}
