// Cover all sets extending a minimal eight-point base.
// Level k appends k labels. Reject only a provable decrease of
// the number of odd edges upon a single or double replacement.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <stdexcept>
#include <vector>
using namespace std;
void need(bool t) {
    if (!t)
        throw logic_error("inconsistent");
}
constexpr int N = 256, A = 2160, L = (A + 63) / 64, M = 8;
int q(int x) { return popcount(unsigned(x & (x >> 4))) & 1; }
using Word = uint64_t;
struct Bits {
    Word s[4]{};
    void set(int i) { s[i / 64] |= Word(1) << (i % 64); }
    void pop(int i) { s[i / 64] &= ~(Word(1) << (i % 64)); }
    int first() const {
        for (int j = 0; j < 4; j++)
            if (s[j])
                return 64 * j + countr_zero(s[j]);
        return N;
    }
    int num() const {
        return popcount(s[0]) + popcount(s[1]) + popcount(s[2]) + popcount(s[3]);
    }
    void join(const Bits &b) {
        for (int j = 0; j < 4; j++)
            s[j] |= b.s[j];
    }
    void meet(const Bits &b) {
        for (int j = 0; j < 4; j++)
            s[j] &= b.s[j];
    }
    bool any() const { return (s[0] | s[1] | s[2] | s[3]) != 0; }
};
struct Choices {
    Word a[L]{};
    void ban(const Choices &c) {
        for (int i = 0; i < L; i++)
            a[i] &= ~c.a[i];
    }
};
Choices all, denied[2 * N];
Bits hit[A][N];
const Choices &conflict(int x, int y) { return denied[(x ^ y) + 256 * (q(x) ^ q(y) ^ 1)]; }
void setup(const char *file) {
    ifstream in(file);
    for (int i = 0; i < A; i++) {
        auto bit = Word(1) << (i % 64);
        all.a[i / 64] |= bit;
        for (int j = 0; j < 15; j++) {
            int s;
            need(bool(in >> s));
            need(0 < s && s < 512 && !(denied[s].a[i / 64] & bit));
            denied[s].a[i / 64] |= bit;
        }
    }
    for (int i = 0; i < A; i++)
        for (int x = 0; x < N; x++)
            for (int y = 0; y < N; y++) {
                if ((conflict(x, y).a[i / 64] >> (i % 64)) & 1)
                    hit[i][x].set(y);
            }
}
using Base = array<int, M>;
struct Stats {
    uint64_t bases = 0, one = 0, two = 0, pre = 0, leaves = 0, refs = 0, bad = 0;
    Stats &operator+=(const Stats &s) {
        bases += s.bases;
        one += s.one;
        two += s.two;
        pre += s.pre;
        leaves += s.leaves;
        refs += s.refs;
        bad += s.bad;
        return *this;
    }
    void print() {
        cerr << bases << " " << one << " " << two << " " << pre << " " << leaves << " "
             << refs << " " << bad << endl;
    }
};
int swapbit(int p) { return (p & 0xEE) | ((p & 1) << 4) | ((p & 16) >> 4); }
struct Search {
    Stats s;
    Base t;
    Choices allowed[N];
    Bits covered[A], edges[N];
    int path[8];
    int family, index;
    void prepare(Base orig) {
        t = orig;
        if (family)
            for (int &x : t)
                x = swapbit(x);
        for (int i = 0; i < A; i++) {
            covered[i] = Bits{};
            for (int x : t)
                covered[i].join(hit[i][x]);
        }
        Choices p = all;
        for (int x : t)
            for (int y : t)
                p.ban(conflict(x, y));
        for (int x = 0; x < N; x++) {
            allowed[x] = p;
            for (int y : t)
                allowed[x].ban(conflict(x, y));
            edges[x] = Bits{};
        }
    }
    Bits basegraph() {
        ++s.bases;
        int d[M]{};
        int a[N][M]{}, deg[N]{};
        for (int i = 0; i < M; i++)
            for (int j = 0; j < M; j++)
                d[i] += q(t[i] ^ t[j]);
        Bits cand;
        vector<int> v;
        for (int x = 0; x < N; x++) {
            if (find(t.begin(), t.end(), x) != t.end())
                continue;
            for (int i = 0; i < M; i++)
                deg[x] += a[x][i] = q(x ^ t[i]);
            bool b = true;
            for (int i = 0; i < M; i++)
                if (deg[x] - a[x][i] < d[i])
                    b = false;
            if (b) {
                v.push_back(x);
                cand.set(x);
            }
        }
        s.one += v.size();
        for (int x : v)
            for (int y : v)
                if (x < y) {
                    bool ok = true;
                    int z = deg[x] + deg[y] + q(x ^ y);
                    for (int i = 0; i < M && ok; i++)
                        for (int j = 0; j < i; j++)
                            if (z - a[x][i] - a[x][j] - a[y][i] - a[y][j] <
                                d[i] + d[j] - q(t[i] ^ t[j])) {
                                ok = false;
                                break;
                            }
                    if (ok) {
                        edges[x].set(y);
                        s.two++;
                    }
                }
        return cand;
    }
    template <int K> void finish(Bits cand) {
        s.pre++;
        s.leaves += cand.num();
        const Word *p[K * (K + 1) / 2];
        int n = 0;
        for (int i = 0; i < K; i++) {
            p[n++] = allowed[path[i]].a;
            for (int j = 0; j < i; j++)
                p[n++] = conflict(path[i], path[j]).a;
        }
        for (int l = 0; l < L; l++) {
            Word bits = ~Word(0);
            int b = 0;
            for (int i = 0; i < K; i++) {
                bits &= p[b++][l];
                for (int j = 0; j < i; j++)
                    bits &= ~p[b++][l];
            }
            while (bits) {
                int id = 64 * l + countr_zero(bits);
                bits &= bits - 1;
                ++s.refs;
                Bits h = covered[id];
                for (int j = 0; j < K; j++)
                    h.join(hit[id][path[j]]);
                cand.meet(h);
                if (!cand.any())
                    return;
            }
        }
        s.bad += cand.num();
#pragma omp critical
        {
            while (cand.any()) {
                int x = cand.first();
                cout << index << " " << family;
                for (int u : t)
                    cout << " " << u;
                for (int i = 0; i < K; i++)
                    cout << " " << path[i];
                cout << " " << x << endl;
                cand.pop(x);
            }
        }
    }
    template <int K, int I = 0> void dfs(Bits cand) {
        if constexpr (I == K)
            finish<K>(cand);
        else {
            for (int x = cand.first(); x < N; x = cand.first()) {
                cand.pop(x);
                Bits next = cand;
                next.meet(edges[x]);
                if (next.any()) {
                    path[I] = x;
                    dfs<K, I + 1>(next);
                }
            }
        }
    }
    void run(Base T, int i, int f, int k) {
        family = f;
        index = i;
        prepare(T);
        Bits c = basegraph();
        switch (k) {
        case 11:
            dfs<2>(c);
            break;
        case 12:
            dfs<3>(c);
            break;
        case 13:
            dfs<4>(c);
            break;
        case 14:
            dfs<5>(c);
            break;
        default:
            throw runtime_error("size");
        }
    }
};
int main(int argc, char **argv) {
    need(argc >= 4);
    setup(argv[1]);
    ifstream in(argv[2]);
    Base t;
    vector<Base> B;
    while (in >> t.front()) {
        for (int i = 1; i < M; i++)
            need(bool(in >> t[i]));
        B.push_back(t);
    }
    int size = atoi(argv[3]), lo = argc >= 5 ? atoi(argv[4]) : 0,
        hi = argc >= 6 ? atoi(argv[5]) : B.size();
    need(hi <= int(B.size()) && hi > lo && lo >= 0);
    Stats total;
#pragma omp parallel
    {
        Search e;
#pragma omp for schedule(dynamic)
        for (int i = lo; i < hi; i++)
            for (int f : {0, 1})
                e.run(B[i], i, f, size);
#pragma omp critical
        total += e.s;
    }
    total.print();
    return total.bad ? 2 : 0;
}
