// Representatives for sets of m <= 9 labels under affine O^+(8,2).
// The check for identifying two sets uses only their affine dependencies
// and pair parities. It is safe to retain extra representatives.
#include <algorithm>
#include <array>
#include <bit>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
constexpr int MAX = 9;
int q(int x) { return popcount(unsigned(x & (x >> 4))) & 1; }
int m;
struct Example {
    using Row = array<int, MAX>;
    Row x{}, deg{};
    // On adding j, check the expression of x[j] in preceding
    // affine combinations, or independence of the prefix.
    Row rel{};
    int rank = 0;
    explicit Example(Row a) : x(a) {
        vector<int> h;
        int b[256]{};
        for (int i = 0; i < m; i++) {
            int t = x[i] ^ x[0];
            deg[i] = 0;
            for (int j = 0; j < m; j++)
                deg[i] += q(x[i] ^ x[j]);
            if (!i) {
                h.push_back(0);
                b[0] = 1;
            } else if (b[t])
                rel[i] = b[t];
            else {
                int n = h.size();
                for (int j = 0; j < n; j++) {
                    int y = h[j] ^ t;
                    b[y] = b[h[j]] ^ 1 ^ (1 << i);
                    h.push_back(y);
                }
                ++rank;
            }
        }
    }
    Row key() const {
        Row s{};
        for (int i = 0; i < m; i++) {
            int c = 0;
            for (int j = 0; j < m; j++)
                if (q(x[i] ^ x[j]))
                    c += 1 << (3 * deg[j]);
            s[i] = c;
        }
        sort(s.begin(), s.begin() + m);
        return s;
    }
    bool matches(const Example &B) const {
        if (rank != B.rank)
            return false;
        int image[MAX]{};
        auto rec = [&](auto &rec, int i, int rest) -> bool {
            if (i == m)
                return true;
            int y = 0;
            for (int j = 0; j < i; j++)
                if ((rel[i] >> j) & 1)
                    y ^= image[j];
            for (int t = 0; t < m; t++)
                if ((rest >> t) & 1) {
                    if (deg[i] != B.deg[t] || (rel[i] && B.x[t] != y))
                        continue;
                    int j = 0;
                    for (; j < i; j++)
                        if (q(x[i] ^ x[j]) != q(B.x[t] ^ image[j]))
                            break;
                    if (j < i)
                        continue;
                    image[i] = B.x[t];
                    if (rec(rec, i + 1, rest ^ (1 << t)))
                        return true;
                }
            return false;
        };
        return rec(rec, 0, (1 << m) - 1);
    }
};
int main(int argc, char **argv) {
    int stop = argc > 1 ? atoi(argv[1]) : 8;
    if (stop < 1 || stop > MAX)
        return 1;
    vector<Example::Row> list(1);
    for (m = 2; m <= stop; m++) {
        vector<Example::Row> out;
        map<Example::Row, vector<Example>> data;
        long long visited = 0;
        for (auto a : list) {
            for (int p = 0; p < 256; p++) {
                if (find(a.begin(), a.begin() + m - 1, p) != a.begin() + m - 1)
                    continue;
                a[m - 1] = p;
                Example h(a);
                ++visited;
                auto &bucket = data[h.key()];
                bool found = false;
                for (auto &k : bucket)
                    if (h.matches(k)) {
                        found = true;
                        break;
                    }
                if (!found) {
                    out.push_back(a);
                    bucket.push_back(h);
                }
            }
        }
        list.swap(out);
        cerr << m << " " << visited << " " << list.size() << endl;
    }
    for (auto T : list)
        for (int j = 0; j < stop; j++)
            cout << T[j] << (j + 1 == stop ? '\n' : ' ');
}
