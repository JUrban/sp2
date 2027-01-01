// Third powers of each bipartite graph of conflicts, by row.
#define AS_LIBRARY
#include "conflict.cpp"
#include <cstdlib>
#include <unordered_map>

struct Hash {
    size_t operator()(const Vec &x) const {
        uint64_t a, b;
        __builtin_memcpy(&a, x.data(), 8);
        __builtin_memcpy(&b, x.data() + 8, 8);
        return (a * 0x9e3779b97f4a7c15ull) ^ (b * 0x517cc1b727220a95ull);
    }
};
using Bag = unordered_map<Vec, int, Hash>;

Vec sub(const Vec &x, const Vec &y) {
    Vec z;
    for (int i = 0; i < 16; i++)
        z[i] = x[i] - y[i];
    return z;
}
int norm(const Vec &x) { return inner_product(x.begin(), x.end(), x.begin(), 0) / 4; }
Bag pairs;
map<int, vector<Vec>> bynorm;
int low, high, rep, sumclass, mask0;
struct Stat {
    int total = 0, bad = 0, fail = 0, least = 1000000000, most = 0;
    Vec missed{};
};
map<int, Stat> summary;
const vector<Vec> *U;
void process(const Vec &x, int n) {
    Stat &r = summary[n];
    int ways = 0;
    for (auto &c : *U) {
        auto it = pairs.find(sub(x, c));
        if (it != pairs.end())
            ways += it->second;
        if (ways && rep == 0)
            break;
    }
    r.total++;
    r.least = min(r.least, ways);
    r.most = max(r.most, ways);
    if (!ways) {
        r.bad++;
        r.missed = x;
        bool down = false;
        for (auto &d : bynorm[8])
            if (norm(sub(x, d)) <= 10) {
                down = true;
                break;
            }
        if (!down)
            r.fail++;
    }
}
void scan(Vec &t, int i, int rest, int n, int s, int w) {
    if (i == 16) {
        if ((s + 128) % 8 == 2 * sumclass && n % 8 == 0 && n >= 4 * low)
            process(t, n / 4);
        return;
    }
    int z = bit(support, i) + 2 * bit(w, i);
    int m = min(z, 4 - z);
    rest -= m * m;
    for (int x = z - 12; x <= 12; x += 4)
        if (rest + x * x + n <= 4 * high) {
            t[i] = x;
            scan(t, i + 1, rest, n + x * x, s + x, w);
        }
}
int main(int argc, char **argv) {
    init();
    low = argc > 1 ? atoi(argv[1]) : 8;
    high = argc > 2 ? atoi(argv[2]) : 14;
    assert(0 < low && low <= high && high <= 36);
    rep = argc > 3 ? atoi(argv[3]) : 1;
    int mult;
    int checked = 0;
    while (cin >> support >> mask0 >> sumclass >> mult) {
        Vec t{};
        pool.clear();
        enumerate(t, 0, 0, 0, 0);
        auto &c = pool.at({mask0, sumclass});
        if (c.count[0] || c.count[1] || !c.count[3])
            continue;
        U = &c.U;
        ++checked;
        pairs.clear();
        summary.clear();
        bynorm.clear();
        for (auto &a : *U)
            for (auto &b : *U)
                pairs[sub(a, b)]++;
        map<int, int> counts;
        for (auto &[x, m] : pairs) {
            counts[norm(x)]++;
            bynorm[norm(x)].push_back(x);
        }
        assert(counts.at(8) >= 4192);
        cout << "class " << support << " " << mask0 << " " << sumclass << " U " << U->size()
             << " differences";
        for (auto &[n, m] : counts)
            cout << " " << n << "/" << m;
        cout << endl;
        for (int f : affine) {
            int w = f ^ mask0;
            int rest = popcount(unsigned(support)) + 4 * popcount(unsigned(w & ~support));
            scan(t, 0, rest, 0, 0, w);
        }
        for (auto &[n, r] : summary) {
            if (n <= 14)
                assert(!r.fail);
            if (n <= 10 || (n <= 14 && U->size() == 512))
                assert(!r.bad);
            cout << n << " " << r.total << " bad " << r.bad << " fail " << r.fail << " range "
                 << r.least << " " << r.most;
            if (r.bad) {
                cout << " eg";
                for (auto a : r.missed)
                    cout << " " << int(a);
            }
            cout << endl;
        }
    }
    assert(checked == 8);
}
