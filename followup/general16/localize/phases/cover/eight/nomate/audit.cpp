// Separate replay. Positive and negative coordinates are bit sets.
// Fix an ordered pair by hand, enumerate the pointwise stabilizer,
// keep its orbits only (never exchange leaves), and use a full
// greedy coloring at each recursive call. Also check the line case.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
void check(bool c) {
    if (!c)
        throw logic_error("inconsistent");
}
constexpr int N = 3840;
struct word {
    unsigned supp, neg;
};
word r[N];
uint32_t key(word v) { return (v.supp << 16) | v.neg; }
map<uint32_t, int> at;
int dot(int i, int j) {
    unsigned both = r[i].supp & r[j].supp;
    if (!both)
        return 99;
    return popcount(both) - 2 * popcount(both & (r[i].neg ^ r[j].neg));
}
vector<unsigned> small;
int a, b;
vector<array<int, N>> group;
void init() {
    int n = 0;
    for (unsigned h = 1; h <= 15; h++) {
        unsigned l = 0;
        for (int i = 0; i < 16; i++)
            if (!(popcount(i & h) & 1))
                l |= 1u << i;
        for (unsigned H : {l, l ^ 65535u})
            for (unsigned s = H; s; s = (s - 1) & H)
                if (popcount(s) & 1) {
                    r[n] = {H, s};
                    at.emplace(key(r[n]), n);
                    n++;
                }
    }
    check(n == N && at.size() == N);
    a = at.at(key({0x5555, 1}));
    b = at.at(key({0x3333, 0x1113}));
    check(dot(a, b) == -2);
    for (unsigned i = 0; i < (1 << 16); i++)
        if (!(popcount(i) & 1)) {
            int t = 0;
            for (int j = 0; j < 16; j++)
                if (i >> j & 1)
                    t ^= j;
            if (!t)
                small.push_back(i);
        }
    check(small.size() == 2048);
    for (int u = 1; u < 16; u += 4)
        for (int v = 2; v < 16; v += 4)
            for (int z = 4; z < 16; z += 4)
                for (int w = 4; w < 16; w += 4)
                    if (z != w) {
                        auto apply = [&](unsigned x) {
                            unsigned y = 0;
                            while (x) {
                                int j = countr_zero(x);
                                x &= x - 1;
                                int k = ((j & 1) ? u : 0) ^ ((j & 2) ? v : 0) ^
                                        ((j & 4) ? z : 0) ^ ((j & 8) ? w : 0);
                                y |= 1u << k;
                            }
                            return y;
                        };
                        for (unsigned c : small)
                            if (!(c & r[a].supp) &&
                                ((c & r[b].supp) == (r[b].neg ^ apply(r[b].neg)))) {
                                array<int, N> g;
                                for (int i = 0; i < N; i++) {
                                    unsigned t = apply(r[i].supp);
                                    g[i] = at.at(key({t, apply(r[i].neg) ^ (t & c)}));
                                }
                                check(g[a] == a && g[b] == b);
                                group.push_back(g);
                            }
                    }
    check(group.size() == 192);
}
using Pair = array<int, 2>;
vector<Pair> jobs() {
    vector<Pair> j{{-1, -1}};
    for (int x = 0; x < N; x++)
        if (dot(b, x) <= 0 && (dot(a, x) == -2 || dot(a, x) == -4)) {
            bool ok = true;
            for (auto &g : group)
                if (g[x] < x)
                    ok = false;
            if (!ok)
                continue;
            j.push_back({x, -1});
            if (dot(a, x) == -4)
                continue;
            for (int y = x + 1; y < N; y++)
                if (dot(b, y) <= 0 && dot(a, y) == -2 && dot(x, y) <= 0) {
                    bool good = true;
                    for (auto &g : group)
                        if (g[y] < x || (g[x] == x && g[y] < y) || (g[y] == x && g[x] < y)) {
                            good = false;
                            break;
                        }
                    if (good)
                        j.push_back({x, y});
                }
        }
    return j;
}
constexpr int M = 1024;
struct Set {
    uint64_t a[M / 64]{};
    void add(int i) { a[i >> 6] |= 1ull << (i & 63); }
    void del(int i) { a[i >> 6] &= ~(1ull << (i & 63)); }
};
struct Audit {
    Set graph[M]{};
    int L;
    uint64_t nodes = 0;
    bool clique(Set cand, int k) {
        ++nodes;
        int order[M], bound[M], last = 0, col = 0;
        Set left = cand;
        for (;;) {
            Set sub = left;
            int m = last;
            ++col;
            for (int t = 0; t < L; t++)
                while (sub.a[t]) {
                    int p = t * 64 + countr_zero(sub.a[t]);
                    order[last] = p;
                    bound[last++] = col;
                    left.del(p);
                    sub.del(p);
                    for (int u = t; u < L; u++)
                        sub.a[u] &= ~graph[p].a[u];
                }
            if (m == last)
                break;
        }
        while (last) {
            int p = order[--last];
            if (bound[last] < k)
                return false;
            if (k == 1)
                return true;
            Set common;
            for (int u = 0; u < L; u++)
                common.a[u] = cand.a[u] & graph[p].a[u];
            cand.del(p);
            if (clique(common, k - 1))
                return true;
        }
        return false;
    }
    void run(Pair job, int id) {
        auto [x, y] = job;
        bool lines = x < 0;
        auto edge = [&](int i, int j) { return lines ? dot(i, j) == 0 : dot(i, j) <= 0; };
        vector<int> v;
        for (int i = 0; i < N; i++)
            if (dot(a, i) == 0) {
                if (lines ? (r[i].neg < (r[i].supp ^ r[i].neg))
                          : (edge(i, b) && edge(i, x) && (y < 0 || edge(i, y))))
                    v.push_back(i);
            }
        int n = v.size();
        check(n <= M);
        L = (n + 63) / 64;
        vector<pair<int, int>> scored;
        for (int i : v) {
            int d = 0;
            for (int j : v)
                d += edge(i, j);
            scored.emplace_back(-d, i);
        }
        sort(scored.begin(), scored.end());
        Set all;
        for (int i = 0; i < n; i++) {
            all.add(i);
            for (int j = 0; j < n; j++)
                if (edge(scored[i].second, scored[j].second))
                    graph[i].add(j);
        }
        check(!clique(all, lines ? 8 : y < 0 ? 14 : 13));
#pragma omp critical
        cout << id << " " << x << " " << y << " " << n << " " << nodes << endl;
    }
};
int main() {
    init();
    auto work = jobs();
    cerr << "ordered-pair cases plus line case " << work.size() << '\n';
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < int(work.size()); i++)
        Audit().run(work[i], i);
}
