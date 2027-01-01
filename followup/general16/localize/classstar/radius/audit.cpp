// Independent check by explicit coloring of all ordered pairs in the lens.
// Compile with a C++20 compiler supporting __int128, no external libraries.
// g++ -O3 -std=c++20 audit.cpp -o /tmp/lens16 && /tmp/lens16 <cert.txt
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;

using W = array<int, 16>;
using Mat = array<W, 16>;
using Int = __int128;
using I64 = int64_t;
void check(bool good) {
    if (!good) {
        cerr << "check failed\n";
        exit(1);
    }
}
constexpr unsigned N = 31320;
constexpr unsigned C = 1490;
constexpr I64 sq = 900000000000000LL;
constexpr W y = {-1, -2, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, -1, 0, 1, 0};
int prod(const W &u, const W &v) { return inner_product(u.begin(), u.end(), v.begin(), 0); }
vector<W> P, L;
map<W, unsigned> which;
vector<int> weight;
void sites() {
    // Enumerate the integral and all-half part by binary index masks.
    // On a hyperplane use 3 plus seven 1s, or two 2s outside.
    int n = 0, p = 0;
    auto push = [&](W w) {
        ++n;
        check(prod(w, w) == 16 && accumulate(w.begin(), w.end(), 0) % 4 == 0);
        bool in = true;
        int b = 0;
        for (int i = 0; i < 16; ++i) {
            if ((w[i] - w[0]) % 2)
                in = false;
            if ((w[i] - w[0]) % 4)
                b ^= i;
        }
        if (in && !b) {
            ++p;
            if (prod(w, y) == 8)
                P.push_back(w);
        }
        if (prod(w, y) == 6) {
            check(which.emplace(w, L.size()).second);
            L.push_back(w);
        }
    };
    for (int j = 0; j < 16; ++j)
        for (int s : {4, -4}) {
            W w{};
            w[j] = s;
            push(w);
        }
    for (unsigned m = 0; m < 65536; ++m) {
        if (popcount(m) % 2 == 0) {
            W w{};
            for (int j = 0; j < 16; ++j)
                w[j] = (m >> j & 1) ? 1 : -1;
            push(w);
        }
        if (popcount(m) != 4)
            continue;
        for (int s = 0; s < 16; ++s) {
            W w{};
            int a = 0;
            for (int j = 0; j < 16; ++j)
                if (m >> j & 1)
                    w[j] = (s >> a++ & 1) ? 2 : -2;
            push(w);
        }
    }
    for (int a = 1; a < 16; ++a)
        for (int c : {0, 1}) {
            vector<int> H, J;
            for (int i = 0; i < 16; ++i)
                ((popcount(unsigned(i & a)) % 2 == c) ? H : J).push_back(i);
            for (unsigned s = 0; s < 256; ++s) {
                W w{};
                for (int j = 0; j < 8; ++j)
                    w[H[j]] = s >> j & 1 ? 1 : -1;
                if (popcount(s) % 2) {
                    for (int i : H) {
                        w[i] *= 3;
                        push(w);
                        w[i] /= 3;
                    }
                } else {
                    for (int i : J)
                        for (int j : J)
                            if (i < j)
                                for (int u : {2, -2})
                                    for (int v : {2, -2}) {
                                        w[i] = u;
                                        w[j] = v;
                                        push(w);
                                        w[i] = w[j] = 0;
                                    }
                }
            }
        }
    check(n == 522720 && p == 4320 && P.size() == 135 && L.size() == N);
    for (const auto &q : L) {
        int w = 0;
        for (const auto &v : P)
            w += prod(q, v) == 12;
        check(w == 1 || w == 2);
        weight.push_back(w);
    }
    check(count(weight.begin(), weight.end(), 1) == 8640);
    cout << "Built " << L.size() << " common contacts and " << P.size()
         << " blocked positions" << endl;
}
I64 number() {
    I64 u;
    check(bool(cin >> u));
    return u;
}
int small() {
    I64 u = number();
    check(-4 <= u && u <= 4);
    return int(u);
}
unsigned pt() {
    W v;
    for (auto &x : v)
        x = small();
    return which.at(v);
}
using Perm = array<unsigned, N>;
array<Perm, 5> g;
void generators() {
    check(number() == 5);
    for (auto &pi : g) {
        Mat h;
        for (auto &r : h)
            for (int &x : r)
                x = small();
        for (int i = 0; i < 16; ++i)
            for (int j = 0; j < 16; ++j)
                check(prod(h[i], h[j]) == 16 * (i == j));
        vector<int> seen(N);
        for (unsigned i = 0; i < N; ++i) {
            W w{};
            for (int j = 0; j < 16; ++j)
                for (int k = 0; k < 16; ++k)
                    w[j] += L[i][k] * h[k][j];
            for (int &x : w) {
                check(x % 4 == 0);
                x /= 4;
            }
            pi[i] = which.at(w);
            check(!seen[pi[i]]++ && weight[pi[i]] == weight[i]);
        }
    }
}
int main() {
    sites();
    generators();
    static_assert(uint64_t(N) * N < UINT32_MAX);
    vector<uint16_t> color(N * N, C);
    vector<I64> coeff;
    vector<unsigned> reps;
    vector<unsigned> q;
    unsigned covered = 0;
    for (int t = 1; t <= 2; ++t) {
        unsigned r = pt();
        check(weight[r] == t);
        int m = (t == 1 ? 446 : 1044);
        check(number() == m);
        for (int j = 0; j < m; ++j) {
            unsigned u = r * N + pt();
            I64 a = number();
            check(-2000000000 < a && a < 2000000000);
            unsigned col = coeff.size();
            coeff.push_back(a);
            reps.push_back(u);
            check(color[u] == C);
            q.clear();
            q.push_back(u);
            color[u] = col;
            for (unsigned k = 0; k < q.size(); ++k) {
                unsigned i = q[k] / N, l = q[k] % N;
                for (auto &pi : g) {
                    unsigned v = N * pi[i] + pi[l];
                    if (color[v] == C) {
                        color[v] = col;
                        q.push_back(v);
                    } else
                        check(color[v] == col);
                }
            }
            covered += q.size();
        }
        cout << "Weight " << t << " has " << m << " ordered pair orbits, cumulative coverage "
             << covered << endl;
    }
    check(covered == N * N && coeff.size() == C);
    int d = 0, a = 0;
    Int mx = -Int(1) * N * 2000000000 * 2000000000;
    for (unsigned u : reps) {
        unsigned i = u / N, j = u % N;
        if (i != j && prod(L[i], L[j]) > 8)
            continue;
        Int v = Int(weight[i]) * weight[j] * sq;
        for (unsigned k = 0; k < N; ++k)
            v += Int(coeff[color[i * N + k]]) * coeff[color[j * N + k]];
        if (i == j) {
            ++d;
            check(v < Int(1075) * weight[i] * sq);
        } else {
            ++a;
            check(v <= 0);
            mx = max(mx, v);
        }
    }
    check(d == 2 && a == 1407 && mx >= INT64_MIN);
    cout << "Checked " << d << " diagonal and " << a << " allowed off-diagonal entries"
         << endl;
    cout << "Maximum signed surplus " << (I64)mx << endl;
    cout << "PASS. Integer weight at most 1074." << endl;
}
