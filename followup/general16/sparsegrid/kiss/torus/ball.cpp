// Discovery program. Prepare the cell-pair sums for several balls of exponents.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <unordered_map>
#include <vector>
using namespace std;
using P = array<int, 16>;
using M = array<P, 16>;
int parity(int u) { return popcount(unsigned(u)) & 1; }
int dot(const P &a, const P &b) {
    int v = 0;
    for (int i = 0; i < 16; ++i)
        v += a[i] * b[i];
    return v;
}
P diff(P a, const P &b) {
    for (int i = 0; i < 16; i++)
        a[i] -= b[i];
    return a;
}
M transpose(const M &a) {
    M b;
    for (int i = 0; i < 16; i++)
        for (int j = 0; j < 16; j++)
            b[i][j] = a[j][i];
    return b;
}
M diag() {
    M r{};
    for (int i = 0; i < 16; i++)
        r[i][i] = 4;
    return r;
}
P act(const P &v, const M &t) {
    P a{};
    for (int i = 0; i < 16; i++)
        if (v[i])
            for (int j = 0; j < 16; j++)
                a[j] += v[i] * t[i][j];
    for (int &i : a) {
        assert(i % 4 == 0);
        i /= 4;
    }
    return a;
}
M mult(const M &a, const M &b) {
    M c{};
    for (int i = 0; i < 16; i++)
        c[i] = act(a[i], b);
    return c;
}
M basis;
int code(P x) {
    int c = 0;
    for (int i = 15; i >= 0; i--) {
        assert(x[i] % basis[i][i] == 0);
        int z = x[i] / basis[i][i];
        c |= (z & 1) << i;
        for (int j = 0; j <= i; j++)
            x[j] -= z * basis[i][j];
    }
    return c;
}
vector<M> generators() {
    ifstream f("basis");
    for (auto &r : basis)
        for (auto &j : r) {
            f >> j;
            assert(f);
        }
    vector<M> G(5);
    for (int i = 0; i < 16; i++) {
        G[0][i][i ^ 1] = 4;
        G[1][i][(2 * i + i / 8) % 16] = 4;
        G[2][i][i ^ ((i & 1) << 1)] = 4;
        G[3][i][i] = i % 4 == 3 ? -4 : 4;
        for (int j = 0; j < 16; j++)
            if ((i >> 2) == (j >> 2))
                G[4][i][j] = parity(i & j & 3) ? -2 : 2;
    }
    return G;
}
void printM(const M &A, ostream &f) {
    for (auto &a : A) {
        for (int i : a)
            f << i << " ";
        f << "\n";
    }
}
void charts(const vector<M> &G) {
    vector<M> T{diag()};
    set<M> seen;
    ofstream f("charts");
    for (int i = 0; i < int(T.size()); ++i) {
        auto A = T[i];
        M key = transpose(A);
        for (auto &v : key)
            if (v < P{})
                for (int &x : v)
                    x = -x;
        sort(key.begin(), key.end());
        if (!seen.insert(key).second)
            continue;
        printM(A, f);
        for (auto &B : G)
            T.push_back(mult(B, A));
    }
    cerr << "charts " << seen.size() << endl;
    assert(seen.size() == 135);
}
mt19937 rnd(43815);
vector<M> stabilizer(P c) {
    auto G = generators();
    charts(G);
    if (c == P{})
        return G;
    // c is four times the center, reduced modulo 4G in the basis of 2G.
    vector<int> idx(65536, -1);
    vector<M> H{diag()};
    idx[code(c)] = 0;
    vector<pair<int, int>> steps;
    for (int i = 0; i < int(H.size()); i++)
        for (int j = 0; j < int(G.size()); j++) {
            M b = mult(H[i], G[j]);
            int k = code(act(c, b));
            if (idx[k] < 0) {
                idx[k] = int(H.size());
                H.push_back(b);
            } else
                steps.emplace_back(i, j);
        }
    shuffle(steps.begin(), steps.end(), rnd);
    cerr << "coset orbit " << H.size() << endl;
    set<M> L;
    for (auto [i, j] : steps) {
        M b = mult(H[i], G[j]);
        b = mult(b, transpose(H[idx[code(act(c, b))]]));
        assert(code(act(c, b)) == code(c));
        if (b != diag())
            L.insert(b);
        if (L.size() >= 10)
            break;
    }
    return {L.begin(), L.end()};
}
void list_points(vector<P> &v, const P &c, P x, int n, int a, int i, int sum) {
    if (i == 16) {
        if (sum % 2 == 0)
            v.push_back(x);
        return;
    }
    int t = parity(a & i) ^ (a >> 4);
    int h = c[i] + 2 * t;
    for (int z = -int(sqrt(n)); z * z <= n; z++) {
        if ((z - h) % 4)
            continue;
        x[i] = z;
        list_points(v, c, x, n - z * z, a, i + 1, sum + (z - h) / 4);
    }
}
using Key = array<int8_t, 16>;
struct Hash {
    size_t operator()(const Key &a) const {
        auto b = bit_cast<array<uint64_t, 2>>(a);
        auto h = b[0] * 11995408973635179863ULL + rotl(b[1] * 1597334677, 31);
        h = (h ^ (h >> 27)) * 0x94d049bb133111ebULL;
        return h ^ (h >> 31);
    }
};
Key key(const P &a) {
    Key v;
    copy(a.begin(), a.end(), v.begin());
    return v;
}
using Perm = vector<int>;
using Rel = vector<int>;
using i64 = long long;
vector<P> X;
int N;
vector<Perm> perms, inv;
vector<int> orb, step, firsts;
void init(const P &c, int n) {
    vector<M> G = stabilizer(c);
    for (int a = 0; a < 32; a++)
        list_points(X, c, P{}, n, a, 0, 0);
    sort(X.begin(), X.end(),
         [](auto &a, auto &b) { return make_pair(dot(a, a), a) < make_pair(dot(b, b), b); });
    N = X.size();
    cerr << "vertices " << N << endl;
    assert(N);
    unordered_map<Key, int, Hash> lookup;
    lookup.reserve(N * 2);
    for (int i = 0; i < N; i++)
        lookup.emplace(key(X[i]), i);
    assert(int(lookup.size()) == N);
    for (auto &g : G) {
        Perm p(N), q(N);
        for (int i = 0; i < N; i++) {
            int t = lookup.at(key(act(X[i], g)));
            p[i] = t;
            q[t] = i;
        }
        perms.push_back(move(p));
        inv.push_back(move(q));
    }
    orb.resize(N, -1);
    step.resize(N, -1);
    for (int r = 0; r < N; r++) {
        if (orb[r] != -1)
            continue;
        orb[r] = firsts.size();
        firsts.push_back(r);
        vector<int> q{r};
        for (int k = 0; k < int(q.size()); k++)
            for (int j = 0; j < int(G.size()); j++) {
                int y = perms[j][q[k]];
                if (orb[y] != -1)
                    continue;
                step[y] = j;
                orb[y] = orb[r];
                q.push_back(y);
            }
        cerr << "orbit " << orb[r] << " norm " << dot(X[r], X[r]) / 16. << " size " << q.size()
             << endl;
    }
}
struct Partition {
    vector<int> cell, rep, pop;
    Partition(int r) : cell(N, -1) {
        vector<int> members;
        for (int i = 0; i < N; i++)
            if (orb[i] == orb[r])
                members.push_back(i);
        vector<Perm> maps;
        if (members.size() == 1)
            maps = perms;
        else
            for (int l = 0; l < 14; l++) {
                int a = members[rnd() % members.size()];
                int k = rnd() % perms.size(), b = perms[k][a];
                vector<int> path;
                for (int h = a; h != r; h = inv[step[h]][h])
                    path.push_back(step[h]);
                reverse(path.begin(), path.end());
                path.push_back(k);
                for (int h = b; h != r; h = inv[step[h]][h])
                    path.push_back(~step[h]);
                Perm f(N);
                iota(f.begin(), f.end(), 0);
                for (int j : path) {
                    const auto &g = j < 0 ? inv[~j] : perms[j];
                    for (int &u : f)
                        u = g[u];
                }
                assert(f[r] == r);
                maps.push_back(move(f));
            }
        for (int u = 0; u < N; u++) {
            if (cell[u] >= 0)
                continue;
            cell[u] = rep.size();
            rep.push_back(u);
            vector<int> q{u};
            for (int i = 0; i < int(q.size()); i++)
                for (auto &f : maps) {
                    int j = f[q[i]];
                    if (cell[j] != -1)
                        continue;
                    cell[j] = cell[u];
                    q.push_back(j);
                }
            pop.push_back(q.size());
        }
        cerr << "stabilizer " << orb[r] << " cells " << rep.size() << endl;
        assert(rep.size() < 1000000);
    }
};
vector<Partition> S;
vector<int> start;
void table(const Partition &H, int id, ostream &out) {
    int q = H.rep.size();
    out << id << " " << q;
    for (int n : H.pop)
        out << " " << n;
    out << "\n";
    for (int i = 0; i < q; i++) {
        int r = H.rep[i], k = orb[r];
        auto &Y = S[k];
        int c = Y.rep.size();
        Perm p = Y.cell;
        // For each vertex, reduce the ordered pair with H.rep[i] to a pair with firsts[k].
        vector<int> path;
        for (int h = r; step[h] >= 0; h = inv[step[h]][h])
            path.push_back(step[h]);
        reverse(path.begin(), path.end());
        Perm tmp(N);
        for (int j : path) {
            const auto &f = inv[j];
            for (int u = 0; u < N; u++)
                tmp[u] = p[f[u]];
            tmp.swap(p);
        }
        assert(p[r] == Y.cell[firsts[k]]);
        vector<int> C(q * c);
        for (int v = 0; v < N; v++)
            C[H.cell[v] * c + p[v]]++;
        for (int j = 0; j < q; j++)
            for (int l = 0; l < c; l++)
                if (C[j * c + l])
                    out << i << ' ' << j << ' ' << start[k] + l << ' '
                        << i64(H.pop[i]) * C[j * c + l] << "\n";
    }
    out << "-1\n";
    out.flush();
}
int main(int argc, char **argv) {
    assert(argc == 4 || argc == 5);
    int limit = argc == 4 ? 600 : stoi(argv[4]);
    int f = stoi(argv[1]);
    P c{};
    if (f == 1)
        c[0] = 4;
    if (f == 2)
        for (int j : {0, 1, 2, 4, 8, 15})
            c[j] = 2;
    if (f == 3)
        c[0] = c[1] = 2;
    if (f == 4) {
        for (int j = 0; j < 8; j++)
            c[j] = 1;
        c[0] = -1;
        c[8] = 2;
    }
    if (f == 5)
        for (int j : {0, 1, 2, 4})
            c[j] = 2;
    init(c, stoi(argv[2]));
    ofstream out(argv[3]);
    int n = 0;
    for (int r : firsts) {
        start.push_back(n);
        S.emplace_back(r);
        n += S.back().rep.size();
    }
    out << n << " " << firsts.size() << endl;
    for (int r : firsts)
        for (int j : S[orb[r]].rep) {
            auto w = diff(X[r], X[j]);
            out << r << " " << j;
            for (int t : w) {
                assert(t % 2 == 0);
                out << " " << t / 2;
            }
            out << "\n";
        }
    for (int i = 0; i < int(S.size()); i++)
        if (int(S[i].rep.size()) <= limit)
            table(S[i], i, out);
        else
            out << i << " 0\n-1\n";
}
