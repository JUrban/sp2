// Labelled configurations without a single safe receiver.  Exploratory.
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
using mask = __uint128_t;
inline int bit(int x, int i) { return (x >> i) & 1; }
inline int par(unsigned x) { return popcount(x) & 1; }
int main() {
    int r, k;
    while (cin >> r >> k) {
        const int n = 1 << r;
        assert(r <= 7);
        vector<int> T(k);
        for (auto &x : T)
            cin >> x;
        vector<int> E(k + 1), C(k + 1);
        vector<set<int>> bad(k + 1);
        for (int i = 1; i <= r; i++)
            E[i] = 1 << (i - 1);
        C[0] = 1;
        E[0] = n - 1;
        for (int i = 0; i < k; i++)
            for (int j = 0; j < k; j++)
                for (int h = 0; h < j; h++) {
                    if (j != i && h != i)
                        bad[i].insert(T[i] ^ T[j] ^ T[h]);
                }
        long long failures = 0, all = 0;
        for (int P = 0; P < (1 << (r * (r - 1) / 2)); P++) {
            array<int, 8> A{};
            int a = 0;
            for (int i = 0; i < r; i++)
                for (int j = i + 1; j < r; j++, a++)
                    if (bit(P, a)) {
                        A[i] ^= 1 << j;
                        A[j] ^= 1 << i;
                    }
            int b[128] = {}, der[128] = {}, F[128] = {1};
            for (int x = 1; x < n; x++) {
                int i = countr_zero((unsigned)x), y = x & (x - 1);
                der[x] = der[y] ^ A[i];
                b[x] = b[y] ^ par(A[i] & y);
                F[x] = 1 - 2 * b[x];
            }
            for (int d = 1; d < n; d *= 2)
                for (int x = 0; x < n; x += d * 2)
                    for (int y = x; y < x + d; y++) {
                        int z = F[y];
                        F[y] += F[y + d];
                        F[y + d] = z - F[y + d];
                    }
            int maxv = 0;
            for (int x = 0; x < n; x++)
                maxv = max(maxv, abs(F[x]));
            if (maxv > 16)
                continue;
            all += n;
            mask live = (n == 128) ? ~mask(0) : (mask(1) << n) - 1;
            for (int i = k; i >= 0 && live; i--) {
                int d = E[i], c = C[i];
                bool ok = true;
                for (int j = r + 1; j < k; j++)
                    ok &= (b[T[j]] ^ par(d & T[j]) ^ c) == (j == i);
                if (!ok)
                    continue;
                int count = (128 + 8 * (1 - 2 * c) * F[d]) / n;
                if (!count)
                    continue;
                if (i == k) {
                    live = 0;
                    break;
                }
                int times[128] = {};
                mask fail = 0;
                for (int z : bad[i])
                    if ((b[z] ^ par(d & z)) == c) {
                        int l = d ^ der[z];
                        if (++times[l] == count)
                            fail |= mask(1) << l;
                    }
                live &= fail;
            }
            for (int l = 0; live; l++, live >>= 1)
                if (live & 1) {
                    failures++;
                    cout << r << ' ' << P << ' ' << l;
                    for (int t : T)
                        cout << ' ' << t;
                    cout << '\n';
                }
        }
        cerr << "rank " << r << " T";
        for (int x : T)
            cerr << ' ' << x;
        cerr << " cases " << all << " missing " << failures << "\n";
    }
}
