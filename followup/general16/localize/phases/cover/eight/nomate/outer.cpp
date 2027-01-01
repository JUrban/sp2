// An exact search for 17 compatible signed affine hyperplanes, excluding
// complementary supports. Vectors are doubled. Products use doubled vectors.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>
using namespace std;
void need(bool x) {
    if (!x)
        throw runtime_error("verification failure");
}
constexpr int N = 3840;
using Vec = array<int, 16>;
using Perm = array<uint16_t, N>;
using Triple = array<int, 3>;
Vec R[N];
int8_t prod[N][N];
map<Vec, int> idx;
int W; // first neighbor of product -2 at root 0
void initialize() {
    int n = 0;
    for (unsigned f = 1; f < 16; f++)
        for (int s = 0; s < 2; s++)
            for (unsigned q = 1; q < 256; q++)
                if (popcount(q) % 2) {
                    int a = 0;
                    for (unsigned j = 0; j < 16; j++)
                        if (popcount(f & j) % 2 == s)
                            R[n][j] = 1 - 2 * int((q >> a++) & 1);
                    need(a == 8);
                    idx[R[n]] = n;
                    n++;
                }
    need(n == N && idx.size() == N);
    W = N;
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            int p = 0, m = 0;
            for (int k = 0; k < 16; k++) {
                int t = R[i][k] * R[j][k];
                p += t;
                m += (t != 0);
            }
            // disjoint supports are forbidden
            prod[i][j] = (m == 0 ? 9 : p);
            if (i == 0 && p == -2)
                W = min(W, j);
        }
    need(W < N);
}
Perm inv(const Perm &p) {
    Perm q;
    for (int i = 0; i < N; i++)
        q[p[i]] = i;
    return q;
}
Perm compose(const Perm &p, const Perm &q) {
    Perm w;
    for (int i = 0; i < N; i++)
        w[i] = p[q[i]];
    return w;
}
vector<Perm> gens() {
    vector<Perm> g(4);
    for (int i = 0; i < N; i++) {
        Vec a{}, b{}, c{}, d{};
        for (int j = 0; j < 16; j++) {
            a[(2 * j) % 16 + j / 8] = R[i][j];
            b[j ^ ((j & 1) << 1)] = R[i][j];
            c[j ^ 1] = R[i][j];
            d[j] = j < 4 ? -R[i][j] : R[i][j];
        }
        g[0][i] = idx.at(a);
        g[1][i] = idx.at(b);
        g[2][i] = idx.at(c);
        g[3][i] = idx.at(d);
    }
    return g;
}
vector<Perm> stabilize(int v, const vector<Perm> &g, vector<Perm> &to) {
    vector<Perm> from(N);
    vector<int> q{v};
    vector<bool> seen(N);
    seen[v] = true;
    iota(from[v].begin(), from[v].end(), 0);
    to[v] = from[v];
    for (size_t t = 0; t < q.size(); t++) {
        int i = q[t];
        for (auto &p : g)
            if (!seen[p[i]]) {
                seen[p[i]] = true;
                q.push_back(p[i]);
                from[p[i]] = compose(p, from[i]);
                to[p[i]] = inv(from[p[i]]);
            }
    }
    for (int i = 0; i < N; i++)
        need(seen[i] == (v == 0 || prod[0][i] == -2));
    set<Perm> st;
    // A subgroup suffices. Coverage below is checked by exhaustion.
    for (int i : q) {
        for (auto &p : g) {
            auto h = compose(to[p[i]], compose(p, from[i]));
            need(h[v] == v);
            st.insert(h);
        }
        if (st.size() >= 48)
            break;
    }
    return vector<Perm>(st.begin(), st.end());
}
vector<Triple> cases() {
    vector<Perm> to(N);
    vector<Perm> H = stabilize(0, gens(), to), K = stabilize(W, H, to);
    vector<Triple> out;
    vector<uint8_t> seen(N), seen3(N * N);
    vector<int> small;
    for (int x = 0; x < N; x++)
        if (prod[W][x] <= 0 && (prod[0][x] == -2 || prod[0][x] == -4)) {
            if (prod[0][x] == -2)
                small.push_back(x);
            if (seen[x])
                continue;
            out.push_back({W, x, -1});
            vector<int> q;
            auto add = [&](int a) {
                need(prod[W][a] <= 0 && prod[0][a] == prod[0][x]);
                if (!seen[a]) {
                    seen[a] = 1;
                    q.push_back(a);
                }
            };
            add(x);
            for (size_t j = 0; j < q.size(); j++) {
                int b = q[j];
                for (auto &p : K)
                    add(p[b]);
                if (prod[0][b] == -2)
                    add(to[b][W]);
            }
        }
    cerr << "degree two cases " << out.size() << '\n';
    for (int x : small)
        for (int y : small)
            if (x < y && prod[x][y] <= 0 && !seen3[N * x + y]) {
                out.push_back({W, x, y});
                vector<pair<int, int>> q;
                auto add = [&](int a, int b) {
                    if (a > b)
                        swap(a, b);
                    need(prod[0][a] == -2 && prod[0][b] == -2 && prod[W][a] <= 0 &&
                         prod[W][b] <= 0 && prod[a][b] <= 0);
                    if (!seen3[N * a + b]) {
                        seen3[N * a + b] = 1;
                        q.emplace_back(a, b);
                    }
                };
                add(x, y);
                for (size_t j = 0; j < q.size(); j++) {
                    auto [a, b] = q[j];
                    for (auto &p : K)
                        add(p[a], p[b]);
                    add(to[a][W], to[a][b]);
                    add(to[b][W], to[b][a]);
                }
            }
    cerr << "total cases " << out.size() << '\n';
    return out;
}
vector<int> residual(Triple s) {
    vector<int> a;
    for (int i = 0; i < N; i++)
        if (prod[0][i] == 0 && prod[s[0]][i] <= 0 && prod[s[1]][i] <= 0 &&
            (s[2] < 0 || prod[s[2]][i] <= 0))
            a.push_back(i);
    return a;
}

// Greedy coloring with bit sets on the neighborhood at this anchor.
template <int L> struct Search {
    static constexpr int limit = 64 * L;
    struct Bits {
        uint64_t a[L]{};
        void set(int i) { a[i / 64] |= uint64_t(1) << (i % 64); }
        void del(int i) { a[i / 64] &= ~(uint64_t(1) << (i % 64)); }
        int first() const {
            for (int i = 0; i < L; i++)
                if (a[i])
                    return 64 * i + countr_zero(a[i]);
            return limit;
        }
        void drop(const Bits &b) {
            for (int i = 0; i < L; i++)
                a[i] &= ~b.a[i];
        }
        int size() const {
            int n = 0;
            for (auto v : a)
                n += popcount(v);
            return n;
        }
        Bits common(const Bits &b) const {
            Bits s;
            for (int i = 0; i < L; i++)
                s.a[i] = a[i] & b.a[i];
            return s;
        }
    };
    Bits adj[limit];
    uint64_t nodes = 0;
    vector<int> sol;
    bool find(Bits v, int k) {
        nodes++;
        Bits rem = v;
        for (int c = 1; c < k; c++) {
            Bits group = rem;
            for (int i = group.first(); i < limit; i = group.first()) {
                group.del(i);
                group.drop(adj[i]);
                rem.del(i);
            }
            if (rem.first() == limit)
                return false;
        }
        for (int i = rem.first(); i < limit; i = rem.first()) {
            rem.del(i);
            v.del(i);
            Bits next = v.common(adj[i]);
            if (k == 1 || (next.size() >= k - 1 && find(next, k - 1))) {
                sol.push_back(i);
                return true;
            }
        }
        return false;
    }
    pair<uint64_t, vector<int>> run(vector<int> a, int k) {
        int n = a.size();
        need(n <= limit);
        vector<pair<int, int>> d;
        for (int i : a) {
            int score = 0;
            for (int j : a)
                if (prod[i][j] <= 0)
                    score++;
            d.emplace_back(-score, i);
        }
        sort(d.begin(), d.end());
        Bits all;
        for (int i = 0; i < n; i++)
            a[i] = d[i].second;
        for (int i = 0; i < n; i++) {
            all.set(i);
            for (int j = 0; j < n; j++)
                if (prod[a[i]][a[j]] <= 0)
                    adj[i].set(j);
        }
        if (find(all, k))
            for (int &x : sol)
                x = a[x];
        return {nodes, sol};
    }
};

int main(int argc, char **argv) {
    initialize();
    auto L = cases();
    int l = argc > 1 ? atoi(argv[1]) : 0, r = argc > 2 ? atoi(argv[2]) : int(L.size());
    need(0 <= l && l < r && r <= int(L.size()));
    int stop = 0;
#pragma omp parallel for schedule(dynamic, 1)
    for (int i = l; i < r; i++) {
        int flag;
#pragma omp atomic read
        flag = stop;
        if (flag)
            continue;
        auto h = L[i];
        auto a = residual(h);
        int k = h[2] < 0 ? 14 : 13;
        auto [nodes, sol] = a.size() <= 384   ? Search<6>().run(a, k)
                            : a.size() <= 512 ? Search<8>().run(a, k)
                            : a.size() <= 640 ? Search<10>().run(a, k)
                                              : Search<12>().run(a, k);
#pragma omp critical
        {
            cout << i << " " << h[0] << " " << h[1] << " " << h[2] << " " << a.size() << " "
                 << nodes;
            if (!sol.empty()) {
                for (int x : sol)
                    cout << " " << x;
#pragma omp atomic write
                stop = 1;
            }
            cout << endl;
        }
    }
    return stop;
}
