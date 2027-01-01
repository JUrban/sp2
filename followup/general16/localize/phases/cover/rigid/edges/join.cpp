// Simultaneous tightness at midpoints shared by a squared-distance-five pair.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
// Throughout, points are doubled. Chart.a is twice a Barnes-Wall
// contact, hence four times a midpoint relative to the selected hole.
using P = array<int8_t, 16>;
using Row = array<P, 14>;
const P x = {2, 2}, y = {-1, 0, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0};
int dot(const P &a, const P &b) {
    int s = 0;
    for (int i = 0; i < 16; i++)
        s += a[i] * b[i];
    return s;
}
P reflect(const P &a) {
    P v{};
    for (int i = 0; i < 16; i++)
        v[i] = x[i] + y[i] - a[i];
    return v;
}
inline bool ok(const P &a, const P &b) {
    int s = 0;
    for (int i = 0; i < 16; i++) {
        int d = a[i] - b[i];
        s += d * d;
    }
    return !s || s >= 16;
}
int parity(int t) { return popcount(unsigned(t)) & 1; }
int q(int t) { return parity(t & (t >> 4)); }
int label(const P &a) {
    int f = 0, b = 0, s = 0;
    for (int i = 0; i < 4; i++)
        f |= ((a[0] ^ a[1 << i]) & 1) << i;
    for (int i = 0; i < 16; i++) {
        assert(((a[i] ^ a[0]) & 1) == parity(i & f));
        int d = (int(a[i]) - (a[i] & 1)) / 2;
        if (d & 1)
            b ^= i;
        s += d;
    }
    assert(!(s & 1));
    return f * 16 + b;
}
struct Chart {
    P a{};
    bool in[256]{};
    vector<P> L[256];
    bool good(const vector<int> &T, int z) const {
        for (int i : T)
            for (int j : T)
                if (in[i ^ j] && q(i ^ z) != q(j ^ z))
                    return false;
        return true;
    }
};
vector<Chart> C;
vector<P> pool[5];
void visit(int i, int left, int a, P p) {
    if (i == 16) {
        if (accumulate(p.begin(), p.end(), 0) % 4)
            return;
        int n = (16 - left) / 4;
        assert(4 * n == dot(p, p));
        pool[n].push_back(p);
        return;
    }
    int t = parity(a & i) ^ (a >> 4);
    for (int j = t - 4; j <= 4; j += 2)
        if (j * j <= left) {
            p[i] = j;
            visit(i + 1, left - j * j, a, p);
        }
}
void init() {
    for (int t = 0; t < 32; t++)
        visit(0, 16, t, P{});
    assert(pool[2].size() == 4320 && pool[3].size() == 61440 && pool[4].size() == 522720);
    assert(label(x) == 1 && label(y) == 16 && dot(x, y) == -2);
    for (auto &a : pool[4])
        if (!label(a) && dot(x, a) == 4 && dot(y, a) == 4) {
            Chart c;
            c.a = a;
            c.in[0] = 1;
            for (auto &r : pool[2])
                if (dot(r, a) == 8)
                    c.in[label(r)] = 1;
            assert(count(begin(c.in), end(c.in), true) == 16);
            C.push_back(move(c));
        }
    assert(C.size() == 105);
    int total = 0;
    for (int n = 2; n <= 4; n++)
        for (auto &r : pool[n])
            if (dot(r, x) <= 2 * n - 4 && dot(r, y) <= 2 * n - 4) {
                int l = label(r);
                for (auto &c : C)
                    if (dot(r, c.a) == 4 * n - 4) {
                        assert(!c.in[l]);
                        c.L[l].push_back(r);
                        ++total;
                    }
            }
    for (auto &c : C) {
        int n = 0;
        for (auto &a : c.L)
            n += a.size();
        assert(n == 1757);
    }
    assert(total == 1757 * 105);
}
using U = unsigned __int128;
int pos(U u) {
    return uint64_t(u) ? countr_zero(uint64_t(u)) : 64 + countr_zero(uint64_t(u >> 64));
}
int sizeOf(U u) { return popcount(uint64_t(u)) + popcount(uint64_t(u >> 64)); }
struct Window {
    vector<P> v;
    int id;
    U G[128]{};
    vector<Row> L;
    Row row{};
    // Search all k-cliques, unless we can stop with cap cliques.
    // In that event the whole window is discarded by the caller.
    void enumerate(U s, int k, size_t cap) {
        if (k == 0) {
            L.push_back(row);
            return;
        }
        if (sizeOf(s) < k)
            return;
        U r = s;
        for (int j = 1; j < k; j++) {
            if (!r)
                return;
            U w = r;
            while (w) {
                int b = pos(w);
                r ^= U(1) << b;
                w = (w & (w - 1)) & ~G[b];
            }
        }
        while (r && L.size() < cap) {
            int b = pos(r);
            s ^= U(1) << b;
            r &= r - 1;
            row[k - 1] = v[b];
            enumerate(s & G[b], k - 1, cap);
        }
    }
    void begin(size_t cap) {
        int n = v.size();
        assert(n < 128);
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++)
                if (ok(v[i], v[j])) {
                    G[i] |= U(1) << j;
                    G[j] |= U(1) << i;
                }
        enumerate((U(1) << n) - 1, 14, cap);
    }
};
bool compatible(const Row &a, const Row &b) {
    for (auto &r : a)
        for (auto &s : b)
            if (!ok(r, s))
                return false;
    return true;
}
using Choices = vector<vector<int>>;
struct Test {
    vector<Window> V;
    int nodes = 0;
    int limit = 10000;
    // Always return "possible" at the node limit, so exhaustive
    // negative results survive any choice of this cutoff.
    bool solve(Choices &C, int k) {
        if (++nodes > limit)
            return true;
        if (k == 0)
            return true;
        int b = -1;
        for (int i = 0; i < int(C.size()); i++)
            if (!C[i].empty() && (b < 0 || C[i].size() < C[b].size()))
                b = i;
        assert(b >= 0);
        for (int r : C[b]) {
            Choices D(C.size());
            bool fine = true;
            for (int j = 0; j < int(C.size()); j++)
                if (j != b && !C[j].empty()) {
                    for (int s : C[j])
                        if (compatible(V[b].L[r], V[j].L[s]))
                            D[j].push_back(s);
                    if (D[j].empty()) {
                        fine = false;
                        break;
                    }
                }
            if (fine && solve(D, k - 1))
                return true;
        }
        return false;
    }
    string run(vector<int> T, size_t cap) {
        vector<Window> W;
        for (int z : {0, 17})
            for (int i = 0; i < 105; i++) {
                auto &c = C[i];
                if (!c.good(T, z))
                    continue;
                Window w;
                w.id = i + 105 * (z > 0);
                for (int t : T)
                    for (auto &p : c.L[t ^ z])
                        w.v.push_back(z ? reflect(p) : p);
                W.push_back(move(w));
            }
        if (W.empty())
            return "none";
        sort(W.begin(), W.end(), [](auto &a, auto &b) { return a.v.size() < b.v.size(); });

        for (auto &w : W) {
            w.begin(cap);
            if (w.L.empty())
                return "one";
            if (w.L.size() < cap)
                V.push_back(move(w));
            if (V.size() == 12 || V.size() == 40 || V.size() == 100) {
                Choices D;
                for (auto &b : V) {
                    D.emplace_back(b.L.size());
                    iota(D.back().begin(), D.back().end(), 0);
                }
                if (!solve(D, D.size()))
                    return "joint";
                nodes = 0;
            }
        }
        Choices D;
        size_t m = cap;
        for (auto &b : V) {
            D.emplace_back(b.L.size());
            m = min(m, b.L.size());
            iota(D.back().begin(), D.back().end(), 0);
        }
        if (!solve(D, D.size()))
            return "joint";
        return string(nodes > limit ? "cut" : "left") + " " + to_string(W.size()) + " " +
               to_string(D.size()) + " " + to_string(m);
    }
};
int main() {
    init();
    vector<string> jobs;
    string s;
    while (getline(cin, s))
        jobs.push_back(s);
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < int(jobs.size()); i++) {
        istringstream f(jobs[i]);
        int c, r, t;
        f >> c >> r;
        vector<int> T;
        while (f >> t)
            T.push_back(t);
        assert(T.size() == 8 || T.size() == 9);
        assert(is_sorted(T.begin(), T.end()) && adjacent_find(T.begin(), T.end()) == T.end());
        assert(T[0] >= 0 && T.back() < 256);
        for (int x : {1, 16})
            assert(binary_search(T.begin(), T.end(), x));
        string u = Test().run(T, 200);
        if (u != "one" && u != "joint" && u != "none")
            u = Test().run(T, 50000);
#pragma omp critical
        cout << jobs[i] << " " << u << endl;
    }
}
