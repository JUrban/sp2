// Verify the orbit reductions for the two balls of frequency coefficients.
// Points in X are doubled integer vectors. The group is used only via
// explicit permutations preserving distances. We need no group order.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using P = array<int8_t, 16>;
using Map = vector<int>;
int norm(const P &x) {
    int v = 0;
    for (int z : x)
        v += z * z;
    return v;
}
const int N = 2800321;
vector<P> X;
int bit(int x) { return popcount(unsigned(x)) % 2; }
void generate(P &x, int f, int j, int budget, int sum) {
    if (j == 16) {
        if (sum % 4 == 0)
            X.push_back(x);
        return;
    }
    int t = bit((16 + j) & f);
    for (int i = t - 4; i <= 4; i += 2)
        if (i * i <= budget) {
            x[j] = i;
            generate(x, f, j + 1, budget - i * i, sum + i);
        }
}
uint64_t pack(const P &x) {
    uint64_t k = 0;
    for (int i : x) {
        assert(i >= -4 && i <= 4);
        k = (k << 4) | (i + 4);
    }
    return k;
}
P action(const P &x, int g) {
    P y{};
    for (int j = 0; j < 16; j++) {
        if (g == 0)
            y[j] = x[(j >> 1) | ((j & 1) << 3)];
        if (g == 1)
            y[j] = x[j ^ 1];
        if (g == 2)
            y[j] = ((j & 3) == 3) ? -x[j] : x[j];
        if (g == 3)
            y[j] = x[j ^ ((j & 1) << 1)];
        if (g == 4) {
            int a = 0;
            for (int k = 0; k < 4; k++)
                a += x[(j & 12) | k] * (bit(j & k) ? -1 : 1);
            assert(a % 2 == 0);
            y[j] = a / 2;
        }
    }
    assert(norm(x) == norm(y));
    return y;
}
Map V[10], parent(N, -1), type(N, -1), base;
vector<Map> members;
void build() {
    P x{};
    for (int f = 0; f < 32; f++)
        generate(x, f, 0, 20, 0);
    assert(X.size() == N);
    sort(X.begin(), X.end(), [](auto &x, auto &y) {
        int s = norm(x), t = norm(y);
        return s != t ? s < t : x < y;
    });
    constexpr int M = 1 << 23;
    vector<uint64_t> keys(N);
    Map values(M, -1);
    auto slot = [&](uint64_t k) {
        uint64_t u = k ^ (k >> 31);
        u *= 0xbdd96349f3448441ULL;
        int j = u >> (64 - 23);
        while (values[j] != -1 && keys[values[j]] != k)
            j = (j + 1) & (M - 1);
        return j;
    };
    for (int j = 0; j < N; j++) {
        keys[j] = pack(X[j]);
        int l = slot(keys[j]);
        assert(values[l] == -1);
        values[l] = j;
    }
    for (int g = 0; g < 5; g++) {
        auto &a = V[2 * g], &b = V[2 * g + 1];
        a.resize(N);
        b.resize(N, -1);
        for (int i = 0; i < N; i++) {
            int j = values[slot(pack(action(X[i], g)))];
            assert(j >= 0 && b[j] == -1);
            a[i] = j;
            b[j] = i;
        }
    }
    for (int j = 0; j < N; j++) {
        if (type[j] != -1)
            continue;
        int k = base.size();
        base.push_back(j);
        type[j] = k;
        Map Q{j};
        for (int i = 0; i < int(Q.size()); i++)
            for (int g = 0; g < 10; g++) {
                int z = V[g][Q[i]];
                if (type[z] == -1) {
                    type[z] = k;
                    parent[z] = g;
                    Q.push_back(z);
                }
            }
        members.push_back(move(Q));
    }
    assert(base.size() == 6);
    assert(X[base[3]][0] == -4);
    int lengths[] = {0, 2, 3, 4, 4, 5};
    int counts[] = {1, 4320, 61440, 4320, 518400, 2211840};
    for (int k = 0; k < 6; k++) {
        assert(norm(X[base[k]]) == 4 * lengths[k] && int(members[k].size()) == counts[k]);
        cerr << "Orbit " << k << " sites " << members[k].size() << " squared norm " << lengths[k]
             << endl;
    }
}
Map to_base(int v) {
    Map w;
    int k = type[v];
    while (v != base[k]) {
        int g = parent[v] ^ 1;
        assert(g >= 0 && g < 10);
        w.push_back(g);
        v = V[g][v];
    }
    return w;
}
Map from_base(int v) {
    auto w = to_base(v);
    reverse(w.begin(), w.end());
    for (int &g : w)
        g ^= 1;
    return w;
}
// Compose a coloring with the action of a word.
Map pull(Map colors, const Map &word) {
    Map b(N);
    for (auto j = word.rbegin(); j != word.rend(); j++) {
        const auto &p = V[*j];
        for (int i = 0; i < N; i++)
            b[i] = colors[p[i]];
        b.swap(colors);
    }
    return colors;
}
struct Union {
    Map link;
    Union() : link(N, -1) {}
    int find(int x) {
        if (link[x] < 0)
            return x;
        return link[x] = find(link[x]);
    }
    void join(int x, int y) {
        x = find(x);
        y = find(y);
        if (x == y)
            return;
        if (link[x] > link[y])
            swap(x, y);
        link[x] += link[y];
        link[y] = x;
    }
};
struct Cells {
    Map id, rep, count;
    void make(int k) {
        Union c;
        if (k == 0) {
            id = type;
            rep = base;
            for (const auto &m : members)
                count.push_back(m.size());
            return;
        }
        mt19937 gen(23154 + 177 * k);
        Map ident(N);
        iota(ident.begin(), ident.end(), 0);
        for (int j = 0; j < 18; j++) {
            int v = members[k][gen() % members[k].size()], g = gen() % 10;
            auto a = from_base(v), b = to_base(V[g][v]);
            a.push_back(g);
            a.insert(a.end(), b.begin(), b.end());
            auto p = pull(ident, a);
            assert(p[base[k]] == base[k]);
            for (int i = 0; i < N; i++)
                c.join(i, p[i]);
        }
        id.resize(N);
        Map index(N, -1);
        for (int i = 0; i < N; i++) {
            int j = c.find(i);
            if (index[j] < 0) {
                index[j] = rep.size();
                rep.push_back(i);
                count.push_back(0);
            }
            int z = index[j];
            id[i] = z;
            count[z]++;
            assert(type[i] == type[rep[z]]);
        }
    }
};
Cells H[6];
int start[6];
void emit(int k) {
    int q = H[k].rep.size();
    assert(q == (k == 2 ? 90 : 49));
    cout << k << " " << q;
    for (int x : H[k].count)
        cout << ' ' << x;
    cout << '\n';
    for (int i = 0; i < q; i++) {
        int r = H[k].rep[i], t = type[r], p = H[t].rep.size();
        // Send the whole ball by a fixed group element taking base[t] to r.
        Map J = pull(H[k].id, from_base(r));
        assert(J[base[t]] == i);
        vector<int> pairs(p * q);
        for (int v = 0; v < N; v++)
            pairs[p * J[v] + H[t].id[v]]++;
        for (int j = 0; j < q; j++) {
            long long total = 0;
            for (int l = 0; l < p; l++)
                if (int x = pairs[p * j + l]) {
                    long long n = 1LL * x * H[k].count[i];
                    total += n;
                    cout << i << " " << j << " " << start[t] + l << " " << n << "\n";
                }
            assert(total == 1LL * H[k].count[i] * H[k].count[j]);
        }
    }
    cout << "-1\n";
    cout.flush();
}
int main() {
    ios::sync_with_stdio(false);
    build();
#pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < 6; k++)
        H[k].make(k);
    int n = 0;
    for (int k = 0; k < 6; k++) {
        start[k] = n;
        n += H[k].rep.size();
        cerr << "Cells " << k << ' ' << H[k].rep.size() << endl;
    }
    long long n7 = 0;
    int cell7 = -1;
    for (int i : members[2]) {
        int s = 0;
        for (int j = 0; j < 16; j++) {
            int t = X[base[1]][j] - X[i][j];
            s += t * t;
        }
        if (s == 28) {
            if (cell7 == -1)
                cell7 = H[1].id[i];
            assert(cell7 == H[1].id[i]);
            n7++;
        }
    }
    assert(n7 * 4320 == 23224320);
    cout << n << " 6\n";
    for (int k = 0; k < 6; k++)
        for (int v : H[k].rep) {
            cout << base[k] << " " << v;
            for (int j = 0; j < 16; j++)
                cout << " " << int(X[base[k]][j]) - X[v][j];
            cout << "\n";
        }
    for (int k = 0; k < 6; k++) {
        if (k == 2 || k == 3)
            emit(k);
        else
            cout << k << " 0\n-1\n";
    }
}
